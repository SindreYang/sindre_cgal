// 原生有/无权直骨架及可复用偏移。按真实边身份处理反向洞环。
#include "compas.h"
#include <CGAL/Boolean_set_operations_2/Gps_polygon_validation.h>
#include <CGAL/Gps_segment_traits_2.h>
#include <CGAL/arrange_offset_polygons_2.h>
#include <CGAL/compute_outer_frame_margin.h>
#include <CGAL/create_offset_polygons_2.h>
#include <CGAL/create_straight_skeleton_from_polygon_with_holes_2.h>
#include <CGAL/create_weighted_straight_skeleton_from_polygon_with_holes_2.h>
#include <nanobind/stl/optional.h>
#include <cmath>
#include <limits>
#include <map>

namespace {
using K=compas::Kernel;
using Point=K::Point_2;
using Poly=CGAL::Polygon_2<K>;
using Pwh=CGAL::Polygon_with_holes_2<K>;
using Skeleton=CGAL::Straight_skeleton_2<K>;
using Pointer=std::shared_ptr<Skeleton>;
using Matrix=compas::RowMatrixXd;
using Contours=std::vector<std::shared_ptr<Poly>>;

struct WeightedRing {
    Poly polygon;
    std::vector<double> weights;

    void reverse()
    {
        // CGAL::Polygon_2 保留首顶点；权重是「入边」。新顺序为
        // [w1, w0, w(n-1), ..., w2]，不能只反转数组。
        polygon.reverse_orientation();
        if (!weights.empty()) {
            std::reverse(weights.begin()+1,weights.end());
            std::rotate(weights.begin(),weights.end()-1,weights.end());
        }
    }
};

WeightedRing read_ring(const Matrix& rows,const Eigen::VectorXd& weights)
{
    if ((rows.cols()!=2 && rows.cols()!=3) || rows.rows()<3 || !rows.allFinite())
        throw std::invalid_argument("Expected a finite XY contour with at least three vertices");
    for (Eigen::Index i=1;i<rows.rows() && rows.cols()==3;++i)
        if (rows(i,2)!=rows(0,2)) throw std::invalid_argument("Straight skeleton contours must be parallel to XY");
    auto length=rows.rows();
    if (rows(0,0)==rows(length-1,0) && rows(0,1)==rows(length-1,1)) --length;
    if (length<3 || (weights.size()!=0 && weights.size()!=length))
        throw std::invalid_argument("Expected one positive weight per non-repeated contour vertex");
    WeightedRing ring;
    for (Eigen::Index i=0;i<length;++i) {
        const Point point(rows(i,0),rows(i,1));
        if (!ring.polygon.is_empty() && point==ring.polygon[ring.polygon.size()-1])
            throw std::invalid_argument("Repeated consecutive skeleton vertices");
        ring.polygon.push_back(point);
    }
    if (!ring.polygon.is_simple() || ring.polygon.orientation()==CGAL::COLLINEAR)
        throw std::invalid_argument("Straight skeleton requires a simple nondegenerate ring");
    for (Eigen::Index i=0;i<weights.size();++i) {
        const double value=weights[i];
        if (!(value>0) || !std::isfinite(value))
            throw std::invalid_argument("Skeleton weights must be finite and positive");
        ring.weights.push_back(value);
    }
    for (std::size_t i=0;i<ring.weights.size();++i) {
        const auto n=ring.weights.size(), j=(i+1)%n;
        if (ring.weights[i]!=ring.weights[j] &&
            CGAL::collinear(ring.polygon[(i+n-1)%n],ring.polygon[i],ring.polygon[j]))
            throw std::invalid_argument("Consecutive collinear skeleton edges must have equal weights");
    }
    return ring;
}

double positive(double time)
{
    if (!(time>0) || !std::isfinite(time))
        throw std::invalid_argument("Expected a positive finite skeleton offset");
    return time;
}

std::optional<double> frame_margin(const WeightedRing& ring,double time)
{
    positive(time);
    if (ring.weights.empty())
        return CGAL::compute_outer_frame_margin(ring.polygon.vertices_begin(),ring.polygon.vertices_end(),time);
    return CGAL::compute_outer_frame_margin(ring.polygon.vertices_begin(),ring.polygon.vertices_end(),
        ring.weights.begin(),ring.weights.end(),time);
}

Pointer checked_skeleton(Pointer skeleton)
{
    if (!skeleton || !skeleton->is_valid())
        throw std::runtime_error("CGAL could not construct a valid straight skeleton");
    return skeleton;
}

Pointer exterior(const WeightedRing& ring,double time)
{
    const auto margin=frame_margin(ring,time);
    const auto box=ring.polygon.bbox();
    if (!margin || !std::isfinite(*margin) ||
        !std::isfinite(box.xmin()-*margin) || !std::isfinite(box.ymin()-*margin) ||
        !std::isfinite(box.xmax()+*margin) || !std::isfinite(box.ymax()+*margin) ||
        !(box.xmin()-*margin<box.xmin() && box.ymin()-*margin<box.ymin() &&
          box.xmax()+*margin>box.xmax() && box.ymax()+*margin>box.ymax()))
        throw std::overflow_error("CGAL exterior frame cannot be represented");
    if (ring.weights.empty())
        return checked_skeleton(CGAL::create_exterior_straight_skeleton_2(time,ring.polygon,K()));
    if (*(std::max_element(ring.weights.begin(),ring.weights.end()))>(std::numeric_limits<double>::max)()/10.0)
        throw std::overflow_error("Exterior frame weight exceeds float64");
    return checked_skeleton(CGAL::create_exterior_weighted_straight_skeleton_2(time,
        ring.polygon.vertices_begin(),ring.polygon.vertices_end(),ring.weights.begin(),ring.weights.end(),K()));
}

Contours checked_offsets(const Pointer& skel,double time)
{
    auto result=CGAL::create_offset_polygons_2<Poly>(time,*skel,K());
    for (const auto& poly:result) {
        if (!poly || poly->size()<3 || !poly->is_simple() || poly->orientation()==CGAL::COLLINEAR)
            throw std::runtime_error("CGAL emitted a degenerate straight skeleton offset ring");
        for (const auto& q:*poly)
            if (!std::isfinite(q.x()) || !std::isfinite(q.y()))
                throw std::overflow_error("Nonfinite straight skeleton offset coordinates");
    }
    return result;
}

Matrix write_ring(const Poly& poly)
{
    Matrix row(poly.size(),3);
    Eigen::Index i=0;
    for (const auto& p:poly) row.row(i++)<<p.x(),p.y(),0.0;
    return row;
}

nb::list arrange(const Contours& contours)
{
    bool success;
    const auto regions=CGAL::arrange_offset_polygons_2<Pwh>(contours,success);
    if (!success) throw std::invalid_argument("An offset hole lacks a containing exterior contour");
    nb::list out;
    for (const auto& region:regions) {
        nb::list component;
        component.append(nb::cast(write_ring(region->outer_boundary())));
        for (auto h=region->holes_begin();h!=region->holes_end();++h) component.append(nb::cast(write_ring(*h)));
        out.append(std::move(component));
    }
    return out;
}

nb::list arrange_input(nb::iterable loops)
{
    Contours rings;
    for (const auto loop:loops)
        rings.push_back(std::make_shared<Poly>(read_ring(nb::cast<Matrix>(loop),Eigen::VectorXd()).polygon));
    return arrange(rings);
}

class StraightSkeleton2 {
    Poly outer_;
    std::vector<Pointer> skeletons_;
    std::optional<double> max_offset_;

public:
    StraightSkeleton2(const Matrix& outer,nb::iterable holes,nb::iterable weights,std::optional<double> max_offset)
        :max_offset_(max_offset)
    {
        std::vector<Matrix> inner;
        std::vector<Eigen::VectorXd> input_weights;
        for (const auto hole:holes) inner.push_back(nb::cast<Matrix>(hole));
        for (const auto row:weights) input_weights.push_back(nb::cast<Eigen::VectorXd>(row));
        if (!input_weights.empty() && input_weights.size()!=inner.size()+1)
            throw std::invalid_argument("Expected one weight array for the exterior and each hole");
        for (const auto& w:input_weights)
            if (w.size()==0) throw std::invalid_argument("Each weighted contour needs one weight per edge");
        const auto get_weights=[&](std::size_t i)->Eigen::VectorXd {
            return input_weights.empty()?Eigen::VectorXd():input_weights.at(i);
        };

        auto main=read_ring(outer,get_weights(0));
        if (main.polygon.orientation()!=CGAL::COUNTERCLOCKWISE) main.reverse();
        outer_=main.polygon;
        std::vector<WeightedRing> inner_rings;
        std::vector<Poly> normalized;
        std::vector<std::vector<double>> native_weights{main.weights};
        for (std::size_t i=0;i<inner.size();++i) {
            const auto& h=inner[i];
            if (outer.cols()==3 && h.cols()==3 && h.rows()!=0 && h(0,2)!=outer(0,2))
                throw std::invalid_argument("Skeleton contour and holes must be coplanar");
            auto ring=read_ring(h,get_weights(i+1));
            if (ring.polygon.orientation()!=CGAL::CLOCKWISE) ring.reverse();
            normalized.push_back(ring.polygon);
            native_weights.push_back(ring.weights);
            inner_rings.push_back(std::move(ring));
        }
        const Pwh region(main.polygon,normalized.begin(),normalized.end());
        if (!CGAL::is_valid_polygon_with_holes(region,CGAL::Gps_segment_traits_2<K>{}))
            throw std::invalid_argument("Invalid straight skeleton exterior and holes");

        if (!max_offset_) {
            if (input_weights.empty())
                skeletons_.push_back(checked_skeleton(CGAL::create_interior_straight_skeleton_2(region,K())));
            else
                skeletons_.push_back(checked_skeleton(CGAL::create_interior_weighted_straight_skeleton_2(
                    region,native_weights,K())));
        } else {
            skeletons_.push_back(exterior(main,*max_offset_));
            // 洞在区域外偏移时向自身内部收缩；沿用官方组合方式，但同时重排其边权。
            for (auto& hole:inner_rings) {
                hole.reverse();
                if (input_weights.empty())
                    skeletons_.push_back(checked_skeleton(CGAL::create_interior_straight_skeleton_2(hole.polygon,K())));
                else
                    skeletons_.push_back(checked_skeleton(CGAL::create_interior_weighted_straight_skeleton_2(
                        hole.polygon.vertices_begin(),hole.polygon.vertices_end(),
                        hole.weights.begin(),hole.weights.end(),K())));
            }
        }
    }

    int components() const { return static_cast<int>(skeletons_.size()); }

    auto graph(int component) const
    {
        if (component<0 || static_cast<std::size_t>(component)>=skeletons_.size())
            throw std::invalid_argument("Unknown straight skeleton component");
        const auto& skel=*skeletons_[component];
        Matrix verts(skel.size_of_vertices(),3);
        Eigen::VectorXi ids(skel.size_of_vertices());
        std::map<Skeleton::Vertex_const_handle,int> vertices;
        for (auto v=skel.vertices_begin();v!=skel.vertices_end();++v) {
            if (v->has_infinite_time()) continue;
            const auto& p=v->point();
            if (!std::isfinite(p.x()) || !std::isfinite(p.y()))
                throw std::overflow_error("Nonfinite straight skeleton node coordinates");
            const auto id=static_cast<int>(vertices.size());
            vertices.emplace(v,id);
            verts.row(id)<<p.x(),p.y(),0.0;
            ids(id)=id;
        }
        verts.conservativeResize(vertices.size(),3);
        ids.conservativeResize(vertices.size());
        compas::RowMatrixXi edges(skel.size_of_halfedges()/2,2);
        Eigen::VectorXi kinds(edges.rows());
        Eigen::Index n=0;
        for (auto h=skel.halfedges_begin();h!=skel.halfedges_end();++h) {
            if (h->id()>h->opposite()->id()) continue;
            const auto a=vertices.find(h->vertex()),b=vertices.find(h->opposite()->vertex());
            if (a==vertices.end() || b==vertices.end()) continue;
            edges.row(n)<<a->second,b->second;
            kinds(n++)=h->is_inner_bisector()?0:(h->is_bisector()?1:2);
        }
        edges.conservativeResize(n,2);
        kinds.conservativeResize(n);
        return std::make_tuple(std::move(verts),std::move(ids),std::move(edges),std::move(kinds));
    }

    nb::list offsets(double time) const
    {
        positive(time);
        if (max_offset_ && time>*max_offset_) throw std::invalid_argument("Offset exceeds the exterior skeleton safety limit");
        auto loops=checked_offsets(skeletons_.front(),time);
        if (!max_offset_) return arrange(loops);
        Contours output;
        int frames=0;
        for (const auto& contour:loops) {
            // 外框是唯一包住整个原始外环的逆时针输出，不依赖原生输出排位。
            const bool is_frame=contour->orientation()==CGAL::COUNTERCLOCKWISE &&
                std::all_of(outer_.vertices_begin(),outer_.vertices_end(),
                    [&](const auto& p) { return contour->bounded_side(p)==CGAL::ON_BOUNDED_SIDE; });
            if (is_frame) { ++frames; continue; }
            contour->reverse_orientation();
            output.push_back(contour);
        }
        if (frames!=1 || output.empty())
            throw std::runtime_error("CGAL exterior offset lacks a unique safe artificial frame");
        for (std::size_t i=1;i<skeletons_.size();++i) {
            auto holes=checked_offsets(skeletons_[i],time);
            for (const auto& hole:holes) {
                hole->reverse_orientation();
                output.push_back(hole);
            }
        }
        return arrange(output);
    }
};
} // namespace

NB_MODULE(_straight_skeleton_modes_2,m)
{
    nb::class_<StraightSkeleton2>(m,"StraightSkeleton2")
        .def(nb::init<const Matrix&,nb::iterable,nb::iterable,std::optional<double>>())
        .def("get_component_count",&StraightSkeleton2::components)
        .def("get_graph",&StraightSkeleton2::graph)
        .def("get_offsets",&StraightSkeleton2::offsets);
    m.def("arrange_offset_rings",&arrange_input);
    m.def("get_outer_frame_margin",[](const Matrix& xy,double time,const Eigen::VectorXd& weights) {
        auto ring=read_ring(xy,weights);
        if (ring.polygon.orientation()!=CGAL::COUNTERCLOCKWISE) ring.reverse();
        const auto value=frame_margin(ring,time);
        return value && std::isfinite(*value)?value:std::nullopt;
    });
}
