// 二维三角剖分原生定位、正则功率距离、CDT 约束链及子约束来源。
#include "cdt_domain.h"
#include "regular_sites_2.h"
#include "voronoi_topology_2.h"
#include <CGAL/Regular_triangulation_adaptation_traits_2.h>
#include <CGAL/Regular_triangulation_adaptation_policies_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <array>
#include <iterator>
#include <limits>
#include <map>
#include <tuple>
#include <vector>

namespace {
using namespace planar_regular;
using Matrix=compas::RowMatrixXd;
using IntMatrix=compas::RowMatrixXi;
constexpr int limit=(std::numeric_limits<int>::max)();

template<class Tri,class Id>
auto conflict_arrays(const Tri& tr,const std::vector<typename Tri::Face_handle>& faces,
                     const std::vector<typename Tri::Edge>& edges,
                     const std::vector<typename Tri::Vertex_handle>& hidden,Id id)
{
    const auto encode=[&](const auto& v) { return tr.is_infinite(v)? -1:id(v); };
    IntMatrix region(faces.size(),3), boundary(edges.size(),2);
    for (Eigen::Index i=0;i<region.rows();++i)
        for (int j=0;j<3;++j) region(i,j)=encode(faces[i]->vertex(j));
    for (Eigen::Index i=0;i<boundary.rows();++i) {
        const auto [face,edge]=edges[i];
        boundary.row(i)<<encode(face->vertex(Tri::ccw(edge))),encode(face->vertex(Tri::cw(edge)));
    }
    std::vector<int> ids;
    for (const auto& v:hidden)
        if (!tr.is_infinite(v)) ids.push_back(id(v));
    std::sort(ids.begin(),ids.end());
    Eigen::VectorXi eliminated(ids.size());
    if (!ids.empty()) std::copy(ids.begin(),ids.end(),eliminated.data());
    return std::make_tuple(std::move(region),std::move(boundary),std::move(eliminated));
}

Point one_point(Rows rows)
{
    Sites::check(rows);
    if (rows.rows()!=1) throw std::invalid_argument("Expected one finite 2D point");
    return Point(rows(0,0),rows(0,1));
}

void write_direction(Matrix& data,Eigen::Index row,const K::Vector_2& direction)
{
    const K::FT scale=(std::max)(CGAL::abs(direction.x()),CGAL::abs(direction.y()));
    if (scale==0) throw std::logic_error("CGAL emitted a zero direction for an unbounded power edge");
    data(row,2)=CGAL::to_double(CGAL::exact(direction.x()/scale));
    data(row,3)=CGAL::to_double(CGAL::exact(direction.y()/scale));
}

class Delaunay2 {
    using Base=CGAL::Triangulation_vertex_base_with_info_2<int,K>;
    using Tds=CGAL::Triangulation_data_structure_2<Base>;
    using Tri=CGAL::Delaunay_triangulation_2<K,Tds>;
    Tri tr_;
public:
    explicit Delaunay2(Rows xy)
    {
        Sites::check(xy);
        std::vector<std::pair<Point,int>> sites;
        sites.reserve(xy.rows());
        for (Eigen::Index i=0;i<xy.rows();++i)
            sites.emplace_back(Point(xy(i,0),xy(i,1)),static_cast<int>(i));
        tr_.insert(sites.begin(),sites.end());
        if (tr_.number_of_vertices()!=sites.size())
            throw std::invalid_argument("Duplicate Delaunay sites are not supported");
    }

    auto conflicts(Rows query) const
    {
        const auto p=one_point(query);
        if (tr_.dimension()!=2)
            throw std::invalid_argument("Native Delaunay conflicts require planar dimension 2");
        std::vector<Tri::Face_handle> faces;
        std::vector<Tri::Edge> boundary;
        tr_.get_conflicts_and_boundary(p,std::back_inserter(faces),std::back_inserter(boundary));
        return conflict_arrays(tr_,faces,boundary,{},[](const auto& v) { return v->info(); });
    }

    IntMatrix locate(Rows queries) const
    {
        Sites::check(queries);
        IntMatrix out=IntMatrix::Constant(queries.rows(),4,-1);
        for (Eigen::Index i=0;i<queries.rows();++i) {
            if (tr_.number_of_vertices()==0) {
                out(i,0)=Tri::OUTSIDE_AFFINE_HULL;
                continue;
            }
            Tri::Locate_type kind;
            int j;
            const auto f=tr_.locate(Point(queries(i,0),queries(i,1)),kind,j);
            out(i,0)=static_cast<int>(kind);
            if (kind==Tri::VERTEX) out(i,1)=f->vertex(j)->info();
            if (kind==Tri::EDGE) {
                if (tr_.dimension()==1) out.row(i).segment<2>(1)<<f->vertex(0)->info(),f->vertex(1)->info();
                else out.row(i).segment<2>(1)<<f->vertex(Tri::ccw(j))->info(),f->vertex(Tri::cw(j))->info();
            }
            if (kind==Tri::FACE) for (int k=0;k<3;++k) out(i,k+1)=f->vertex(k)->info();
        }
        return out;
    }
};

class Regular2 {
    Sites sites_;
public:
    Regular2(Rows xy,Weights w) : sites_(xy,w) {}

    auto geometry() const
    {
        const auto& t=sites_.graph;
        if (t.number_of_faces()>limit) throw std::overflow_error("Too many regular triangulation faces");
        IntMatrix faces(t.dimension()==2 ? t.number_of_faces() : 0,3);
        Eigen::VectorXi visible(t.number_of_vertices());
        Eigen::Index i=0;
        for (auto v=t.finite_vertices_begin();v!=t.finite_vertices_end();++v) visible[i++]=sites_.id(v->point());
        if (visible.size()>1) std::sort(visible.data(),visible.data()+visible.size());
        i=0;
        if (t.dimension()==2)
            for (auto f=t.finite_faces_begin();f!=t.finite_faces_end();++f,++i)
                for (int j=0;j<3;++j) faces(i,j)=sites_.id(f->vertex(j)->point());
        return std::make_tuple(std::move(faces),std::move(visible));
    }

    Eigen::VectorXi hidden() const
    {
        const auto& t=sites_.graph;
        Eigen::VectorXi out(t.number_of_hidden_vertices());
        Eigen::Index i=0;
        for (auto v=t.hidden_vertices_begin();v!=t.hidden_vertices_end();++v) out[i++]=sites_.id(v->point());
        if (out.size()>1) std::sort(out.data(),out.data()+out.size());
        return out;
    }

    auto conflicts(Rows query,double weight) const
    {
        const auto p=one_point(query);
        if (!std::isfinite(weight)) throw std::invalid_argument("Expected finite planar weight");
        const auto& tr=sites_.graph;
        if (tr.dimension()!=2)
            throw std::invalid_argument("Native regular conflicts require planar dimension 2");
        const Weighted site(p,K::FT(weight));
        std::vector<Graph::Face_handle> faces;
        std::vector<Graph::Edge> boundary;
        std::vector<Graph::Vertex_handle> hidden;
        if (!sites_.ids.contains(std::make_pair(p,site.weight())))
            tr.get_conflicts_and_boundary_and_hidden_vertices(site,std::back_inserter(faces),
                std::back_inserter(boundary),std::back_inserter(hidden));
        return conflict_arrays(tr,faces,boundary,hidden,[this](const auto& v) { return sites_.id(v->point()); });
    }

    auto voronoi() const
    {
        using AT=CGAL::Regular_triangulation_adaptation_traits_2<Graph>;
        using AP=CGAL::Regular_triangulation_caching_degeneracy_removal_policy_2<Graph>;
        return voronoi_topology::adapt<AT,AP>(sites_.graph,[this](const auto& v) { return sites_.id(v->point()); });
    }

    auto power_dual() const
    {
        const auto& tr=sites_.graph;
        const auto nfaces=tr.dimension()==2?tr.number_of_faces():0;
        IntMatrix face_sites(nfaces,3);
        Matrix centers(nfaces,2);
        planar::RoundedVertices rounded;
        Eigen::Index i=0;
        if (tr.dimension()==2)
            for (auto it=tr.finite_faces_begin();it!=tr.finite_faces_end();++it,++i) {
                const auto [x,y]=rounded(tr.dual(Graph::Face_handle(it)));
                centers.row(i)<<x,y;
                for (int j=0;j<3;++j) face_sites(i,j)=sites_.id(it->vertex(j)->point());
            }
        using Edge=Graph::Edge;
        std::vector<Edge> edges;
        if (tr.dimension()>=1) edges.assign(tr.finite_edges_begin(),tr.finite_edges_end());
        IntMatrix edge_sites(edges.size(),2);
        Eigen::VectorXi kind(edges.size());
        Matrix values(edges.size(),4);
        for (i=0;i<edge_sites.rows();++i) {
            const auto [face,edge]=edges[i];
            edge_sites.row(i)<<sites_.id(face->vertex(Graph::ccw(edge))->point()),
                               sites_.id(face->vertex(Graph::cw(edge))->point());
            const auto native=tr.dual(edges[i]);
            if (const auto* s=CGAL::object_cast<K::Segment_2>(&native)) {
                kind[i]=0;
                const auto [x,y]=rounded(s->source());
                const auto [u,v]=rounded(s->target());
                values.row(i)<<x,y,u,v;
            } else if (const auto* r=CGAL::object_cast<K::Ray_2>(&native)) {
                kind[i]=1;
                const auto [x,y]=rounded(r->source());
                values(i,0)=x; values(i,1)=y;
                write_direction(values,i,r->to_vector());
            } else if (const auto* l=CGAL::object_cast<K::Line_2>(&native)) {
                kind[i]=2;
                const auto [x,y]=rounded(l->point(0));
                values(i,0)=x; values(i,1)=y;
                write_direction(values,i,l->to_vector());
            } else throw std::logic_error("Unsupported CGAL power-diagram edge type");
        }
        return std::make_tuple(std::move(face_sites),std::move(centers),std::move(edge_sites),
                               std::move(kind),std::move(values));
    }

    auto nearest_power(Rows queries) const
    {
        Sites::check(queries);
        Eigen::VectorXi ids=Eigen::VectorXi::Constant(queries.rows(),-1);
        Eigen::VectorXd distances=Eigen::VectorXd::Constant(queries.rows(),
                                    std::numeric_limits<double>::quiet_NaN());
        for (Eigen::Index i=0;i<queries.rows() && sites_.graph.number_of_vertices()>0;++i) {
            const Point p(queries(i,0),queries(i,1));
            const auto& wp=sites_.graph.nearest_power_vertex(p)->point();
            ids[i]=sites_.id(wp);
            distances[i]=CGAL::to_double(CGAL::exact(CGAL::squared_distance(p,wp.point())-wp.weight()));
            if (!std::isfinite(distances[i])) throw std::overflow_error("Power distance exceeds float64");
        }
        return std::make_tuple(std::move(ids),std::move(distances));
    }
};

template<class Int>
Eigen::VectorXi array(const std::vector<Int>& items)
{
    Eigen::VectorXi out(items.size());
    std::copy(items.begin(),items.end(),out.data());
    return out;
}

int offset(std::size_t n)
{
    if (n>limit) throw std::overflow_error("CDT hierarchy exceeds int32 support");
    return static_cast<int>(n);
}

auto hierarchy(Rows boundary,Rows internal,const std::vector<Matrix>& holes,
               const std::vector<Matrix>& curves)
{
    using CDT=CGAL::Constrained_Delaunay_triangulation_2<K,CGAL::Default,CGAL::Exact_intersections_tag>;
    using Tri=CGAL::Constrained_triangulation_plus_2<CDT>;
    using Vertex=Tri::Vertex_handle;
    Tri tr;
    std::vector<Tri::Constraint_id> ids;
    cdt_domain::insert_constraints(tr,boundary,internal,holes,curves,&ids);
    Matrix vertices(offset(tr.number_of_vertices()),2);
    std::map<Vertex,int> index;
    planar::RoundedVertices rounded;
    for (auto v:tr.finite_vertex_handles()) {
        const auto id=static_cast<int>(index.size());
        index.emplace(v,id);
        const auto [x,y]=rounded(v->point());
        vertices.row(id)<<x,y;
    }

    std::map<Tri::Constraint_id,int> ordinal;
    std::vector<int> source_offsets{0},source_vertices;
    for (auto id:ids) {
        ordinal.emplace(id,static_cast<int>(ordinal.size()));
        for (auto v:tr.vertices_in_constraint(id)) source_vertices.push_back(index.at(v));
        source_offsets.push_back(offset(source_vertices.size()));
    }

    IntMatrix edges(offset(tr.number_of_subconstraints()),2);
    std::vector<int> ctx_offsets{0};
    std::vector<std::array<int,2>> contexts;
    std::size_t i=0;
    for (const auto& [v,w]:tr.subconstraints()) {
        edges.row(i++)<<index.at(v),index.at(w);
        const auto start=contexts.size();
        for (const auto& c:tr.contexts(v,w))
            contexts.push_back({{ordinal.at(c.id()), *c.current()==v ? 1 : -1}});
        std::sort(contexts.begin()+static_cast<std::ptrdiff_t>(start),contexts.end());
        ctx_offsets.push_back(offset(contexts.size()));
    }
    IntMatrix origins(contexts.size(),2);
    for (std::size_t j=0;j<contexts.size();++j) origins.row(j)<<contexts[j][0],contexts[j][1];
    return std::make_tuple(std::move(vertices),array(source_offsets),array(source_vertices),std::move(edges),
                           array(ctx_offsets),std::move(origins));
}
}

NB_MODULE(_planar_triangulation_modes,m)
{
    nb::class_<Delaunay2>(m,"PlanarDelaunay2")
        .def(nb::init<Rows>(),"points"_a)
        .def("locate",&Delaunay2::locate,"queries"_a)
        .def("get_conflicts",&Delaunay2::conflicts,"point"_a);
    nb::class_<Regular2>(m,"RegularTriangulation2")
        .def(nb::init<Rows,Weights>(),"points"_a,"weights"_a)
        .def("get_geometry",&Regular2::geometry)
        .def("get_hidden_sites",&Regular2::hidden)
        .def("get_nearest_power_sites",&Regular2::nearest_power,"queries"_a)
        .def("get_conflicts",&Regular2::conflicts,"point"_a,"weight"_a)
        .def("get_power_dual",&Regular2::power_dual)
        .def("get_voronoi_topology",&Regular2::voronoi);
    m.def("get_cdt_constraint_hierarchy",&hierarchy,"boundary"_a,"points"_a,"holes"_a,"curves"_a);
}
