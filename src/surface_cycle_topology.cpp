// CGAL 原生曲面路径、同伦、加权不可收缩环及面宽。
#include "checked_mesh_query.h"
#include <CGAL/Curves_on_surface_topology.h>
#include <CGAL/Path_on_surface.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Random.h>
#include <CGAL/Surface_mesh_topology/internal/Edge_weight_functor.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/iterator.h>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace {
using Mesh=mesh_query::Mesh;
namespace SMT=CGAL::Surface_mesh_topology;
using Path=SMT::Path_on_surface<Mesh>;
using Topology=SMT::Curves_on_surface_topology<Mesh>;
using Ids=Eigen::VectorXi;
using D=Eigen::VectorXd;
using I=compas::RowMatrixXi;
using MeshVertex=Mesh::Vertex_index;
using Halfedge=Mesh::Halfedge_index;
using Face=Mesh::Face_index;
constexpr auto index_max=(std::numeric_limits<int>::max)();
constexpr int path_limit=1'000'000;

Mesh validated(mesh_query::VRef v,mesh_query::FRef f,bool allow_boundary)
{
    if (f.rows()==0 || f.rows()>index_max/6)
        throw std::invalid_argument("Expected a nonempty triangle mesh within halfedge capacity");
    auto mesh=mesh_query::make_query_mesh(v,f);
    if (!allow_boundary && !CGAL::is_closed(mesh))
        throw std::invalid_argument("Expected a closed oriented triangle manifold");
    for (const auto vertex:mesh.vertices())
        if (mesh.is_isolated(vertex)) throw std::invalid_argument("Isolated mesh vertex");
    std::vector<Halfedge> bad;
    CGAL::Polygon_mesh_processing::non_manifold_vertices(mesh,std::back_inserter(bad));
    if (!bad.empty()) throw std::invalid_argument("Nonmanifold mesh vertex");

    std::vector<bool> visited(mesh.number_of_faces(),false);
    std::vector<Face> connected{*mesh.faces().begin()};
    visited[connected[0].idx()]=true;
    for (std::size_t i=0;i<connected.size();++i) {
        for (const auto h:CGAL::halfedges_around_face(mesh.halfedge(connected[i]),mesh)) {
            const auto other=mesh.face(mesh.opposite(h));
            if (other!=Mesh::null_face() && !visited[other.idx()]) {
                visited[other.idx()]=true;
                connected.push_back(other);
            }
        }
    }
    if (connected.size()!=mesh.number_of_faces())
        throw std::invalid_argument("Expected one connected surface component");
    return mesh;
}

MeshVertex vertex_at(const Mesh& mesh,int row)
{
    if (row<0 || std::size_t(row)>=mesh.number_of_vertices())
        throw std::invalid_argument("Cycle vertex index out of range");
    return MeshVertex(row);
}

Halfedge edge_between(const Mesh& mesh,int a,int b)
{
    if (a==b) throw std::invalid_argument("Repeated adjacent vertex does not form a mesh edge");
    const auto h=mesh.halfedge(vertex_at(mesh,a),vertex_at(mesh,b));
    if (h==Mesh::null_halfedge())
        throw std::invalid_argument("Consecutive path vertices must share a mesh edge");
    return h;
}

Ids path_rows(const Mesh& mesh,const Path& path,int anchor=-1)
{
    if (path.is_empty()) return anchor<0 ? Ids(0) : Ids::Constant(1,anchor).eval();
    if (path.length()>=std::size_t(index_max))
        throw std::overflow_error("CGAL path exceeds the int32 index limit");
    Ids out(path.length()+1);
    for (std::size_t i=0;i<path.length();++i) {
        const auto h=path.get_ith_dart(i);
        if (h==Mesh::null_halfedge())
            throw std::runtime_error("CGAL returned an invalid native halfedge");
        auto a=mesh.source(h),b=mesh.target(h);
        if (path.get_ith_flip(i)) std::swap(a,b);
        if (i && static_cast<int>(a.idx())!=out(i))
            throw std::runtime_error("CGAL path is not contiguous");
        out(i)=static_cast<int>(a.idx());
        out(i+1)=static_cast<int>(b.idx());
    }
    if ((out(0)==out(out.size()-1))!=path.is_closed())
        throw std::runtime_error("CGAL path has inconsistent closed status");
    return out;
}

// 先持有原生网格，再让曲面路径保留它的内部视图。
class SurfacePath {
    std::shared_ptr<const Mesh> mesh_;
    Path path_;
    int anchor_=-1;

public:
    SurfacePath(std::shared_ptr<const Mesh> mesh,const Ids& rows)
        :mesh_(std::move(mesh)),path_(*mesh_)
    {
        if (rows.size()>path_limit+1) throw std::invalid_argument("Surface path exceeds the step limit");
        if (rows.size()) {
            vertex_at(*mesh_,rows(0));
            anchor_=rows(0);
        }
        for (Eigen::Index i=1;i<rows.size();++i)
            path_.push_back(edge_between(*mesh_,rows(i-1),rows(i)),false,false);
        if (!path_.is_empty()) path_.update_is_closed();
    }

    const Mesh* owner() const { return mesh_.get(); }
    const Path& native() const { return path_; }
    Ids vertices() const {return path_rows(*mesh_,path_,anchor_);}
    bool empty() const { return path_.is_empty() && anchor_<0; }
    bool closed() const {return (path_.is_empty() && anchor_>=0) || path_.is_closed();}
    int start() const {
        if (path_.is_empty()) return anchor_;
        const auto h=path_.get_ith_dart(0);
        return static_cast<int>((path_.front_flip() ? mesh_->target(h) : mesh_->source(h)).idx());
    }
    int end() const {
        if (path_.is_empty()) return anchor_;
        const auto h=path_.get_ith_dart(path_.length()-1);
        return static_cast<int>((path_.back_flip() ? mesh_->source(h) : mesh_->target(h)).idx());
    }
    bool simple() const {
        if (path_.is_empty()) return true;
        // CGAL 6.2.1 的 Face_graph_wrapper 不支持 is_simple 的通用单胞标记。
        // 在已校验的流形网格中，0/1 单胞分别对应原生顶点和无向边描述符。
        const auto rows=vertices();
        std::unordered_set<int> seen_vertices;
        std::unordered_set<Mesh::size_type> seen_edges;
        for (Eigen::Index i=0;i+1<rows.size();++i) {
            const auto edge=mesh_->edge(path_.get_ith_dart(i));
            if (!seen_vertices.insert(rows(i)).second || !seen_edges.insert(edge.idx()).second)
                return false;
        }
        return closed() || seen_vertices.insert(rows(rows.size()-1)).second;
    }
    void append(int row) {
        vertex_at(*mesh_,row);
        if (path_.length()>=path_limit) throw std::invalid_argument("Surface path exceeds the step limit");
        if (empty()) { anchor_=row; return; }
        path_.push_back(edge_between(*mesh_,end(),row));
    }
    void extend(const SurfacePath& rhs) {
        if (owner()!=rhs.owner()) throw std::invalid_argument("Paths must belong to the same surface");
        if (rhs.empty()) return;
        if (path_.length()+rhs.path_.length()>path_limit) throw std::invalid_argument("Surface path exceeds the step limit");
        if (empty()) { path_=rhs.path_; anchor_=rhs.anchor_; return; }
        if (end()!=rhs.start()) throw std::invalid_argument("Surface paths must meet at their endpoints");
        if (!rhs.path_.is_empty()) path_+=rhs.path_;
    }
    void reverse() {path_.reverse();}
    void clear() {path_.clear();anchor_=-1;}
};

struct Edge_weights {
    using Weight_t=double;
    const Mesh& mesh;
    const std::vector<double>& weights;
    double operator()(Halfedge h) const {
        if (h==Mesh::null_halfedge()) throw std::runtime_error("CGAL requested a weight for an invalid halfedge");
        const auto row=mesh.edge(h).idx();
        if (row>=weights.size()) throw std::runtime_error("CGAL requested an invalid surface edge");
        return weights[row];
    }
};

class SurfaceCycleTopology {
    std::shared_ptr<const Mesh> mesh_;
    Topology top_;
    bool closed_;

    void require_closed() const {
        if (!closed_) throw std::invalid_argument("Shortest cycles and face width require a closed surface");
    }

    void validate_path(const SurfacePath& path) const {
        if (mesh_.get()!=path.owner()) throw std::invalid_argument("Path belongs to a different surface");
        if (path.empty()) throw std::invalid_argument("Expected a nonempty vertex path");
    }

    Halfedge base_dart(int base) const {
        return mesh_->opposite(mesh_->halfedge(vertex_at(*mesh_,base)));
    }

    Ids checked_cycle(const Path& path,int base) const
    {
        auto out=path_rows(*mesh_,path);
        if (out.size() && (!path.is_closed() || (base>=0 && out(0)!=base)))
            throw std::runtime_error("CGAL returned a cycle with the wrong endpoints");
        return out;
    }

    template<class Weight>
    std::tuple<Ids,double> find_weighted(int base,const Weight& weight) {
        const auto path=base<0 ? top_.compute_shortest_non_contractible_cycle(weight) :
                                top_.compute_shortest_non_contractible_cycle_with_base_point(base_dart(base),weight);
        auto rows=checked_cycle(path,base);
        double cost=0.;
        for (std::size_t i=0;i<path.length();++i) cost+=weight(path.get_ith_dart(i));
        if (!std::isfinite(cost)) throw std::overflow_error("Native surface cycle cost exceeds float64");
        return {std::move(rows),cost};
    }

public:
    SurfaceCycleTopology(mesh_query::VRef v,mesh_query::FRef f,bool allow_boundary)
        : mesh_(std::make_shared<Mesh>(validated(v,f,allow_boundary))),top_(*mesh_),closed_(CGAL::is_closed(*mesh_)) {}
    SurfaceCycleTopology(const SurfaceCycleTopology&)=delete;
    SurfaceCycleTopology& operator=(const SurfaceCycleTopology&)=delete;

    std::shared_ptr<SurfacePath> make_path(const Ids& rows) const {
        return std::make_shared<SurfacePath>(mesh_,rows);
    }

    bool contractible(const Ids& rows) {
        if (!rows.size() || rows(0)!=rows(rows.size()-1))
            throw std::invalid_argument("An edge cycle must start and end at the same vertex");
        const SurfacePath p(mesh_,rows);
        return p.native().is_empty() || top_.is_contractible(p.native());
    }

    bool contractible_path(const SurfacePath& path) {
        validate_path(path);
        if (!path.closed()) throw std::invalid_argument("Contractibility requires a closed path");
        return path.native().is_empty() || top_.is_contractible(path.native());
    }

    bool freely_homotopic(const SurfacePath& a,const SurfacePath& b) {
        validate_path(a); validate_path(b);
        if (!a.closed() || !b.closed()) throw std::invalid_argument("Free homotopy requires two closed paths");
        return top_.are_freely_homotopic(a.native(),b.native());
    }

    bool fixed_homotopic(const SurfacePath& a,const SurfacePath& b) {
        validate_path(a); validate_path(b);
        if (a.start()!=b.start() || a.end()!=b.end()) return false;
        if (a.native().is_empty()) return top_.is_contractible(b.native());
        if (b.native().is_empty()) return top_.is_contractible(a.native());
        return top_.are_base_point_homotopic(a.native(),b.native());
    }

    bool homotopic_simple(const SurfacePath& p) {
        validate_path(p);
        if (!p.closed()) throw std::invalid_argument("A closed path is required for simple-cycle homotopy");
        return top_.is_homotopic_to_simple_cycle(p.native());
    }

    Ids shortest(int base) {
        require_closed();
        if (base < -1) throw std::invalid_argument("Invalid cycle base vertex");
        const auto path=base==-1?top_.compute_edge_width():
            top_.compute_shortest_non_contractible_cycle_with_base_point(base_dart(base));
        return checked_cycle(path,base);
    }

    std::tuple<Ids,double> weighted(int base,const I& pairs,const D& values,bool euclidean) {
        require_closed();
        if (base<-1 || pairs.cols()!=2 || pairs.rows()!=values.size())
            throw std::invalid_argument("Invalid surface cycle base or edge weights");
        if (euclidean) {
            if (values.size()) throw std::invalid_argument("Euclidean and custom edge weights cannot be combined");
            for (auto e:mesh_->edges()) {
                auto h=mesh_->halfedge(e);
                const auto q=CGAL::squared_distance(mesh_->point(mesh_->source(h)),mesh_->point(mesh_->target(h)));
                if (!(q>0.) || !std::isfinite(q))
                    throw std::invalid_argument("Euclidean edge lengths must be positive and representable");
            }
            return find_weighted(base,SMT::Euclidean_length_weight_functor<Mesh>(*mesh_));
        }
        if (std::size_t(values.size())!=mesh_->number_of_edges())
            throw std::invalid_argument("Custom weights require exactly one value per mesh edge");
        std::vector<double> weights(mesh_->number_of_edges(),0.);
        const double limit=(std::numeric_limits<double>::max)()/(4.*weights.size());
        for (Eigen::Index i=0;i<pairs.rows();++i) {
            const auto h=edge_between(*mesh_,pairs(i,0),pairs(i,1));
            const auto row=mesh_->edge(h).idx();
            if (row>=weights.size() || weights[row]>0. || !(values(i)>0.) || values(i)>limit || !std::isfinite(values(i)))
                throw std::invalid_argument("Custom edge weights must be unique, positive and safely summable");
            weights[row]=values(i);
        }
        return find_weighted(base,Edge_weights{*mesh_,weights});
    }

    I face_width() {
        require_closed();
        const auto curve=top_.compute_face_width();
        I result(curve.size(),2);
        for (std::size_t i=0;i<curve.size();++i) {
            const auto h=curve[i];
            if (h==Mesh::null_halfedge() || mesh_->is_border(h))
                throw std::runtime_error("CGAL returned a face-width path without an incident face");
            result.row(i)<<mesh_->source(h).idx(),mesh_->face(h).idx();
        }
        return result;
    }

    Ids random_walk(int steps,bool always_closed,std::uint32_t seed,int max_steps) const {
        if (steps<1 || steps>path_limit || max_steps<steps || max_steps>path_limit)
            throw std::invalid_argument("Invalid random walk length or maximum step count");
        CGAL::Random rng(seed);
        Path path(*mesh_);
        if (!always_closed) {
            path.generate_random_path(static_cast<std::size_t>(steps),rng,true,true);
        } else {
            // CGAL 原生闭游走循环不设截止点；沿用原生每一步，显式限制总尝试数。
            for (int i=0;(i<steps || !path.is_closed()) && i<max_steps;++i)
                if (!path.extend_path_randomly(rng,true,true))
                    throw std::runtime_error("CGAL could not extend the random surface path");
            if (!path.is_closed() || path.length()<std::size_t(steps))
                throw std::runtime_error("Random surface cycle did not close within max_steps");
        }
        if (path.length()<std::size_t(steps))
            throw std::runtime_error("CGAL returned a shorter random path than requested");
        return path_rows(*mesh_,path);
    }
};
}

NB_MODULE(_surface_cycle_topology,m)
{
    nb::class_<SurfacePath>(m,"SurfacePath")
        .def("vertices",&SurfacePath::vertices)
        .def("is_closed",&SurfacePath::closed)
        .def("is_simple",&SurfacePath::simple)
        .def("append",&SurfacePath::append)
        .def("extend",&SurfacePath::extend)
        .def("reverse",&SurfacePath::reverse)
        .def("clear",&SurfacePath::clear);
    nb::class_<SurfaceCycleTopology>(m,"SurfaceCycleTopology")
        .def(nb::init<mesh_query::VRef,mesh_query::FRef,bool>(),"vertices"_a,"faces"_a,"allow_boundary"_a=false)
        .def("is_contractible",&SurfaceCycleTopology::contractible,"vertices"_a)
        .def("shortest",&SurfaceCycleTopology::shortest,"base_vertex"_a)
        .def("make_path",&SurfaceCycleTopology::make_path)
        .def("contractible_path",&SurfaceCycleTopology::contractible_path)
        .def("freely_homotopic",&SurfaceCycleTopology::freely_homotopic)
        .def("fixed_homotopic",&SurfaceCycleTopology::fixed_homotopic)
        .def("homotopic_simple",&SurfaceCycleTopology::homotopic_simple)
        .def("weighted",&SurfaceCycleTopology::weighted)
        .def("face_width",&SurfaceCycleTopology::face_width)
        .def("random_walk",&SurfaceCycleTopology::random_walk);
}
