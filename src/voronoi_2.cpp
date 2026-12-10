// 平面点站点 Voronoi 适配器：精确拓扑、退化边消除和全部平距站点。
#include "compas.h"
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Delaunay_triangulation_adaptation_policies_2.h>
#include <CGAL/Delaunay_triangulation_adaptation_traits_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Voronoi_diagram_2.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <variant>
#include <vector>

namespace {
using K = CGAL::Exact_predicates_exact_constructions_kernel;
using DT = CGAL::Delaunay_triangulation_2<K>;
using AT = CGAL::Delaunay_triangulation_adaptation_traits_2<DT>;
using AP = CGAL::Delaunay_triangulation_caching_degeneracy_removal_policy_2<DT>;
using VD = CGAL::Voronoi_diagram_2<DT,AT,AP>;
using Point = K::Point_2;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;

Eigen::Vector2d coordinates(const Point& p)
{
    Eigen::Vector2d out(CGAL::to_double(p.x()),CGAL::to_double(p.y()));
    if (!out.allFinite()) throw std::overflow_error("Voronoi coordinate exceeds finite float64 range");
    return out;
}

Eigen::Vector2d unit(const K::Vector_2& v)
{
    const K::FT scale=std::max(CGAL::abs(v.x()),CGAL::abs(v.y()));
    if (scale==K::FT(0)) throw std::runtime_error("Unexpected degenerate Voronoi direction");
    Eigen::Vector2d direction(CGAL::to_double(v.x()/scale),CGAL::to_double(v.y()/scale));
    return direction.normalized();
}

template<class Container>
auto csr(const Container& lists)
{
    Eigen::VectorXi offsets(lists.size()+1);
    std::vector<int> flat;
    offsets[0]=0;
    for (std::size_t i=0;i<lists.size();++i) {
        const std::size_t max=(std::numeric_limits<int>::max)();
        if (lists[i].size()>max-flat.size())
            throw std::overflow_error("Too many Voronoi site references for int32 offsets");
        flat.insert(flat.end(),lists[i].begin(),lists[i].end());
        offsets[i+1]=static_cast<int>(flat.size());
    }
    Eigen::VectorXi sites(flat.size());
    std::copy(flat.begin(),flat.end(),sites.data());
    return std::make_tuple(std::move(offsets),std::move(sites));
}

struct PointLess {
    bool operator()(const Point& a,const Point& b) const
    { return CGAL::compare_xy(a,b)==CGAL::SMALLER; }
};

class VoronoiDiagram2 {
    std::map<Point,int,PointLess> origins_;
    Eigen::VectorXi representatives_;
    VD diagram_;

    static void validate(Rows rows)
    {
        if (rows.cols()!=2 || !rows.allFinite() || rows.rows()>(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite (N, 2) coordinates with int32 indices");
    }

    int site_id(const DT::Vertex_handle& v) const
    {
        return origins_.at(v->point());
    }

    std::array<int,2> neighbors(const VD::Halfedge& h) const
    {
        int a=site_id(h.up()), b=site_id(h.down());
        if (a>b) std::swap(a,b);
        return {a,b};
    }

    std::set<int> vertex_sites(const VD::Vertex& vertex) const
    {
        std::set<int> ids;
        auto circ=vertex.incident_halfedges();
        const auto start=circ;
        do {
            const auto adj=neighbors(*circ);
            ids.insert(adj.begin(),adj.end());
            ++circ;
        } while (circ!=start);
        return ids;
    }

public:
    explicit VoronoiDiagram2(Rows points)
    {
        validate(points);
        representatives_.resize(points.rows());
        std::vector<Point> unique;
        unique.reserve(points.rows());
        for (Eigen::Index i=0;i<points.rows();++i) {
            Point p(points(i,0),points(i,1));
            const auto [it,is_new]=origins_.emplace(p,static_cast<int>(i));
            if (is_new) unique.push_back(p);
            representatives_[i]=it->second;
        }
        DT tri(unique.begin(),unique.end());
        if (tri.number_of_vertices()!=unique.size())
            throw std::runtime_error("CGAL did not retain all distinct point sites");
        // 先批量建 DT，再由 Voronoi 适配器消除共圆带来的零长对偶边。
        VD v(tri,true);
        diagram_.swap(v);
    }

    auto geometry() const
    {
        std::map<Point,int,PointLess> ids;
        for (auto vit=diagram_.vertices_begin();vit!=diagram_.vertices_end();++vit)
            ids.emplace(vit->point(),-1);
        if (ids.size()>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
            throw std::overflow_error("Too many Voronoi vertices for int32 indices");
        compas::RowMatrixXd V(ids.size(),2);
        std::set<std::array<double,2>> seen;
        int row=0;
        for (auto& [p,i]: ids) {
            i=row++;
            const auto q=coordinates(p);
            if (!seen.insert({q.x(),q.y()}).second)
                throw std::runtime_error("Distinct Voronoi vertices collapse in float64 output");
            V.row(i)=q;
        }
        auto vertex_id=[&](const VD::Vertex_handle& h){return ids.at(h->point());};
        std::vector<std::set<int>> incident(ids.size());
        std::vector<std::array<int,4>> segments;
        struct Ray {std::array<int,3> ids; Eigen::Vector2d direction;};
        struct Line {std::array<int,2> ids; Eigen::Vector2d anchor,direction;};
        std::vector<Ray> rays;
        std::vector<Line> lines;

        for (auto eit=diagram_.edges_begin();eit!=diagram_.edges_end();++eit) {
            const auto adj=neighbors(*eit);
            if (eit->is_segment()) {
                int a=vertex_id(eit->source()), b=vertex_id(eit->target());
                if (a>b) std::swap(a,b);
                segments.push_back({a,b,adj[0],adj[1]});
                incident[a].insert(adj.begin(),adj.end());
                incident[b].insert(adj.begin(),adj.end());
            } else if (eit->is_ray()) {
                const int a=vertex_id(eit->has_source()?eit->source():eit->target());
                const auto dual=diagram_.dual().dual(eit->dual());
                const auto* ray=CGAL::object_cast<K::Ray_2>(&dual);
                if (!ray) throw std::runtime_error("Expected Delaunay dual ray geometry");
                rays.push_back({{a,adj[0],adj[1]},unit(ray->to_vector())});
                incident[a].insert(adj.begin(),adj.end());
            } else if (eit->is_bisector()) {
                // 仿射维数为 1 的无限中垂线：其两个站点来自适配器原生边。
                const auto a=eit->up()->point(), b=eit->down()->point();
                auto dir=unit((b-a).perpendicular(CGAL::COUNTERCLOCKWISE));
                if (dir.x()<0. || (dir.x()==0. && dir.y()<0.)) dir=-dir;
                lines.push_back({adj,coordinates(CGAL::midpoint(a,b)),dir});
            } else throw std::runtime_error("Unexpected Voronoi edge type");
        }
        std::sort(segments.begin(),segments.end());
        std::sort(rays.begin(),rays.end(),[](const Ray& a,const Ray& b){return a.ids<b.ids;});
        std::sort(lines.begin(),lines.end(),[](const Line& a,const Line& b){return a.ids<b.ids;});
        compas::RowMatrixXi S(segments.size(),4), R(rays.size(),3), L(lines.size(),2);
        compas::RowMatrixXd RD(rays.size(),2), LD(lines.size(),4);
        for (std::size_t i=0;i<segments.size();++i)
            S.row(i)<<segments[i][0],segments[i][1],segments[i][2],segments[i][3];
        for (std::size_t i=0;i<rays.size();++i) {
            R.row(i)<<rays[i].ids[0],rays[i].ids[1],rays[i].ids[2];
            RD.row(i)=rays[i].direction;
        }
        for (std::size_t i=0;i<lines.size();++i) {
            L.row(i)<<lines[i].ids[0],lines[i].ids[1];
            LD.row(i)<<lines[i].anchor.transpose(),lines[i].direction.transpose();
        }
        auto [offsets,sites]=csr(incident);
        return std::make_tuple(std::move(V),std::move(S),std::move(R),std::move(RD),
                               std::move(L),std::move(LD),representatives_,std::move(offsets),std::move(sites));
    }

    auto locate(Rows queries) const
    {
        validate(queries);
        std::vector<std::set<int>> all(queries.rows());
        Eigen::VectorXi dim(queries.rows());
        for (Eigen::Index i=0;i<queries.rows();++i) {
            if (origins_.empty()) {
                dim[i]=-1;
                continue;
            }
            const auto value=diagram_.locate(Point(queries(i,0),queries(i,1)));
            if (const auto* f=std::get_if<VD::Face_handle>(&value)) {
                dim[i]=2;
                all[i].insert(site_id((*f)->dual()));
            } else if (const auto* e=std::get_if<VD::Halfedge_handle>(&value)) {
                dim[i]=1;
                const auto adj=neighbors(**e);
                all[i].insert(adj.begin(),adj.end());
            } else if (const auto* v=std::get_if<VD::Vertex_handle>(&value)) {
                dim[i]=0;
                all[i]=vertex_sites(**v);
            } else throw std::runtime_error("Unexpected Voronoi location type");
        }
        auto [offsets,sites]=csr(all);
        return std::make_tuple(std::move(dim),std::move(offsets),std::move(sites));
    }
};
}

NB_MODULE(_voronoi_2,m)
{
    nb::class_<VoronoiDiagram2>(m,"VoronoiDiagram2")
        .def(nb::init<Rows>(),"points"_a)
        .def("get_geometry",&VoronoiDiagram2::geometry)
        .def("locate",&VoronoiDiagram2::locate,"queries"_a);
}
