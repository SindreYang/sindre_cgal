// CGAL 二维 Alpha Wrap：为点、线段或三角形汤重建有孔多面域。
#include "compas.h"
#include <CGAL/Multipolygon_with_holes_2.h>
#include <CGAL/alpha_wrap_2.h>
#include <CGAL/Intersections_2/Segment_2_Segment_2.h>
#include <CGAL/box_intersection_d.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using K = compas::Kernel;
using Matrix = compas::RowMatrixXd;
using Rows = Eigen::Ref<const Matrix>;
using Multi = CGAL::Multipolygon_with_holes_2<K>;

// 关闭原生流形修补后，环可在顶点相切，但不接受真正交叉或重叠的边。
template<class Ring>
void validate_weak_ring(const Ring& ring)
{
    using Segment=K::Segment_2;
    using Box=CGAL::Box_intersection_d::Box_with_info_d<double,2,std::size_t>;
    std::vector<Segment> edges;
    std::vector<Box> boxes;
    edges.reserve(ring.size()); boxes.reserve(ring.size());
    for (auto e=ring.edges_begin();e!=ring.edges_end();++e) {
        if (e->source()==e->target()) throw std::runtime_error("CGAL Alpha Wrap 2 returned a zero-length boundary edge");
        boxes.emplace_back(e->bbox(),edges.size());
        edges.push_back(*e);
    }
    CGAL::box_self_intersection_d(boxes.begin(),boxes.end(),[&](const auto& aa,const auto& bb) {
        const auto& a=edges[aa.info()]; const auto& b=edges[bb.info()];
        if (!CGAL::do_intersect(a,b)) return;
        const auto shared=[&](const auto& p) {return p==b.source() || p==b.target();};
        const auto inside=[&](const Segment& s,const auto& p) {return p!=s.source() && p!=s.target() && s.has_on(p);};
        if (!(shared(a.source()) || shared(a.target())) || (shared(a.source()) && shared(a.target()))
            || inside(a,b.source()) || inside(a,b.target()) || inside(b,a.source()) || inside(b,a.target()))
            throw std::runtime_error("CGAL Alpha Wrap 2 returned crossed or overlapping boundary edges");
    });
}

template<class Ring>
CGAL::Bounded_side side_of_ring(const Ring& ring,const K::Point_2& p,bool allow)
{
    // Polygon_2::bounded_side 有强简单性前置条件；弱简单环沿用奇偶侧定义。
    return allow ? CGAL::bounded_side_2(ring.begin(),ring.end(),p,K{}) : ring.bounded_side(p);
}

template<class Ring>
nb::object export_ring(const Ring& ring, CGAL::Orientation orientation,bool allow)
{
    if (ring.size() < 3)
        throw std::runtime_error("CGAL Alpha Wrap 2 returned a collapsed ring");
    Matrix rows(ring.size(), 2);
    Eigen::Index i=0;
    for (const auto& p : ring) rows.row(i++) << p.x(), p.y();
    if (!rows.allFinite())
        throw std::runtime_error("CGAL Alpha Wrap 2 returned nonfinite coordinates");
    const bool simple=ring.is_simple();
    if (!simple && !allow) throw std::runtime_error("CGAL Alpha Wrap 2 returned an invalid ring");
    if (!simple) validate_weak_ring(ring);
    const auto result_orientation=simple ? ring.orientation() :
        CGAL::Polygon::internal::orientation_2_no_precondition(ring.begin(),ring.end(),K{});
    if (result_orientation!=orientation)
        throw std::runtime_error("CGAL Alpha Wrap 2 returned an invalid ring orientation");
    return nb::cast(std::move(rows));
}

nb::list get_wrap(Rows rows, double alpha, double offset, Rows cavity_points,bool allow_nonmanifold,bool keep_inner_components)
{
    if (rows.rows()==0 || (rows.cols()!=2 && rows.cols()!=4 && rows.cols()!=6) || !rows.allFinite())
        throw std::invalid_argument("Expected nonempty finite 2D primitives");
    if (!(std::isfinite(alpha) && alpha > 0. && std::isfinite(offset) && offset > 0.))
        throw std::invalid_argument("alpha and offset must be finite positive lengths");
    // CGAL 原生距离以平方计算；拒绝平方无法表示的长度。
    if (!std::isnormal(alpha*alpha) || !std::isnormal(offset*offset))
        throw std::invalid_argument("alpha or offset outside representable squared-length range");

    if (cavity_points.cols()!=2 || !cavity_points.allFinite())
        throw std::invalid_argument("Expected finite (N,2) cavity points");
    double xmax = rows.col(0).maxCoeff(), ymax = rows.col(1).maxCoeff();
    for (Eigen::Index j=2;j<rows.cols();j+=2) {
        xmax = (std::max)(xmax, rows.col(j).maxCoeff());
        ymax = (std::max)(ymax, rows.col(j+1).maxCoeff());
    }
    double max_coord = rows.cwiseAbs().maxCoeff();
    if (cavity_points.size())
        max_coord = (std::max)(max_coord, cavity_points.cwiseAbs().maxCoeff());
    const double limit = std::sqrt((std::numeric_limits<double>::max)())/128.;
    const double resolution = max_coord * (std::numeric_limits<double>::epsilon)();
    if ((std::max)({max_coord, alpha, offset}) > limit || (std::min)(alpha, offset) <= resolution)
        throw std::invalid_argument("Coordinate scale and wrapping lengths are not numerically compatible");

    // 种子模式不从无穷远开始，在外部额外放置种子以生成外轮廓。
    std::vector<K::Point_2> seeds;
    if (cavity_points.rows()) {
        const double pad = 16.*(alpha+offset);
        seeds.emplace_back(xmax+pad,ymax+pad);
        for (Eigen::Index i=0;i<cavity_points.rows();++i)
            seeds.emplace_back(cavity_points(i,0),cavity_points(i,1));
    }
    const auto options = CGAL::parameters::seed_points(std::cref(seeds))
        .do_enforce_manifoldness(!allow_nonmanifold).keep_inner_connected_components(keep_inner_components);
    const auto point = [&](Eigen::Index row, Eigen::Index col) {
        return K::Point_2(rows(row,col), rows(row,col+1));
    };
    Multi result;
    if (rows.cols()==2) {
        std::vector<K::Point_2> points;
        points.reserve(rows.rows());
        for (Eigen::Index i=0;i<rows.rows();++i) points.push_back(point(i,0));
        CGAL::alpha_wrap_2(points,alpha,offset,result,options);
    } else if (rows.cols()==4) {
        std::vector<K::Segment_2> segments;
        segments.reserve(rows.rows());
        for (Eigen::Index i=0;i<rows.rows();++i) {
            const auto a=point(i,0), b=point(i,2);
            if (a==b) throw std::invalid_argument("Zero-length segment");
            segments.emplace_back(a,b);
        }
        CGAL::alpha_wrap_2(segments,alpha,offset,result,options);
    } else {
        std::vector<K::Triangle_2> triangles;
        triangles.reserve(rows.rows());
        for (Eigen::Index i=0;i<rows.rows();++i) {
            const auto a=point(i,0), b=point(i,2), c=point(i,4);
            if (CGAL::collinear(a,b,c))
                throw std::invalid_argument("Degenerate triangle");
            triangles.emplace_back(a,b,c);
        }
        CGAL::alpha_wrap_2(triangles,alpha,offset,result,options);
    }

    if (result.is_empty())
        throw std::runtime_error("CGAL Alpha Wrap 2 produced no enclosing region");
    nb::list polygons;
    for (const auto& p : result.polygons_with_holes()) {
        if (p.is_unbounded())
            throw std::runtime_error("CGAL Alpha Wrap 2 returned an unbounded region");
        nb::list rings;
        rings.append(export_ring(p.outer_boundary(),CGAL::COUNTERCLOCKWISE,allow_nonmanifold));
        for (auto it=p.holes_begin();it!=p.holes_end();++it)
            rings.append(export_ring(*it,CGAL::CLOCKWISE,allow_nonmanifold));
        polygons.append(std::move(rings));
    }
    // 上游可能跳过不适用的种子；不把未实现的开腔请求当作成功。
    for (auto seed=seeds.begin()+(seeds.empty()?0:1);seed!=seeds.end();++seed) {
        for (const auto& p : result.polygons_with_holes()) {
            if (p.is_unbounded())
                throw std::runtime_error("CGAL Alpha Wrap 2 returned an unbounded region");
            if (side_of_ring(p.outer_boundary(),*seed,allow_nonmanifold)==CGAL::ON_UNBOUNDED_SIDE)
                continue;
            bool in_hole=false;
            for (auto it=p.holes_begin();it!=p.holes_end();++it)
                if (side_of_ring(*it,*seed,allow_nonmanifold)==CGAL::ON_BOUNDED_SIDE) { in_hole=true; break; }
            if (!in_hole)
                throw std::runtime_error("CGAL Alpha Wrap 2 could not open the requested cavity");
        }
    }
    return polygons;
}
}

NB_MODULE(_alpha_wrap_2, m) {
    m.def("wrap",&get_wrap,"primitives"_a,"alpha"_a,"offset"_a,"cavity_points"_a,
          "allow_nonmanifold"_a=false,"keep_inner_components"_a=false);
}
