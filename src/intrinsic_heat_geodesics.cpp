// CGAL 内蕴 Delaunay 热法：独立求每个源的场，再取逐点最小值。
#include "checked_mesh_query.h"
#include <CGAL/Heat_method_3/Surface_mesh_geodesic_distances_3.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <cmath>
#include <iterator>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <variant>
#include <vector>

namespace {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using Point=compas::Point;
using Vec=Eigen::Vector3d;
namespace Heat=CGAL::Heat_method_3;
namespace PMP=CGAL::Polygon_mesh_processing;

constexpr std::size_t allowed_source_vertex_products=30'000'000;

// 默认的严格面校验保留。仅显式 IDT 模式允许不同坐标的共线三角面，
// 交给 CGAL 6.2.1 原生 mollify，不焊接顶点、不修改传入几何。
Mesh heat_mesh(VRef vertices,FRef faces,bool mollify)
{
    if (faces.rows()==0) throw std::invalid_argument("Heat requires a nonempty triangle surface");
    Mesh mesh;
    if (!mollify) {
        mesh=mesh_query::make_query_mesh(vertices,faces);
    } else {
        const auto limit=(std::numeric_limits<int>::max)();
        if (vertices.cols()!=3 || faces.cols()!=3 || !vertices.allFinite() ||
            vertices.rows()>limit || faces.rows()>limit)
            throw std::invalid_argument("Expected finite vertices and 32-bit triangle indices");
        for (Eigen::Index i=0;i<faces.rows();++i) {
            const int a=faces(i,0),b=faces(i,1),c=faces(i,2);
            if ((faces.row(i).array()<0).any() || (faces.row(i).array()>=vertices.rows()).any() ||
                a==b || b==c || a==c)
                throw std::invalid_argument("Invalid or degenerate face indices for intrinsic mollification");
        }
        mesh=compas::mesh_from_vertices_and_faces(vertices,faces);
        if (mesh.number_of_faces()!=static_cast<std::size_t>(faces.rows()))
            throw std::invalid_argument("Invalid mesh topology: triangle insertion rejected");
    }
    for (auto v:mesh.vertices())
        if (mesh.halfedge(v)==Mesh::null_halfedge())
            throw std::invalid_argument("Intrinsic heat requires no isolated vertices");
    std::vector<Mesh::Halfedge_index> umbrellas;
    PMP::non_manifold_vertices(mesh,std::back_inserter(umbrellas));
    if (!umbrellas.empty())
        throw std::invalid_argument("Intrinsic heat requires manifold mesh vertices");
    auto components=mesh.add_property_map<Mesh::Face_index,std::size_t>("f:component").first;
    if (PMP::connected_components(mesh,components)!=1)
        throw std::invalid_argument("Intrinsic heat requires one connected surface");
    mesh.remove_property_map(components);
    return mesh;
}

std::set<int> heat_sources(Eigen::Ref<const Eigen::VectorXi> source_rows,Eigen::Index n)
{
    std::set<int> sources;
    for (Eigen::Index i=0;i<source_rows.size();++i) {
        const int source=source_rows[i];
        if (source<0 || source>=n)
            throw std::invalid_argument("Intrinsic heat source vertex index is out of range");
        sources.insert(source);
    }
    return sources;
}

double normalize_heat_mesh(Mesh& mesh,VRef vertices,bool mollify)
{
    const Vec lo=vertices.colwise().minCoeff(), hi=vertices.colwise().maxCoeff(),
              span=hi-lo, center=lo+span/2;
    const double scale=span.maxCoeff();
    if (!span.allFinite() || !(scale>0.))
        throw std::invalid_argument("Intrinsic heat input scale is not representable");
    std::set<Point> unique;
    for (auto v:mesh.vertices()) {
        const Vec x=(vertices.row(v.idx()).transpose()-center)/scale;
        const Point p(x.x(),x.y(),x.z());
        if (!unique.insert(p).second)
            throw std::invalid_argument("Intrinsic heat requires distinct positions at the common scale");
        mesh.point(v)=p;
    }
    bool has_area=false;
    for (auto f:mesh.faces()) {
        const auto h=mesh.halfedge(f);
        const Point& a=mesh.point(mesh.source(h));
        const Point& b=mesh.point(mesh.target(h));
        const Point& c=mesh.point(mesh.target(mesh.next(h)));
        const auto min_sq=(std::numeric_limits<double>::min)();
        if (CGAL::cross_product(b-a,c-a).squared_length()>min_sq) {
            has_area=true;
        } else if (!mollify || !CGAL::collinear(a,b,c)
                   || !((b-a).squared_length()>min_sq && (c-a).squared_length()>min_sq
                        && (c-b).squared_length()>min_sq)) {
            throw std::invalid_argument("Intrinsic heat face degenerates at the common scale");
        }
    }
    if (!has_area) throw std::invalid_argument("Intrinsic mollification requires at least one nondegenerate triangle");
    return scale;
}

Eigen::VectorXd estimate(VRef vertices,FRef faces,Eigen::Ref<const Eigen::VectorXi> source_rows)
{
    if (faces.rows()==0 || source_rows.size()==0)
        throw std::invalid_argument("Intrinsic heat requires a nonempty triangle surface and source vertices");
    auto mesh=heat_mesh(vertices,faces,false);
    const auto sources=heat_sources(source_rows,vertices.rows());
    if (sources.size()==static_cast<std::size_t>(vertices.rows()))
        return Eigen::VectorXd::Zero(vertices.rows()).eval();
    if (sources.size()>allowed_source_vertex_products/static_cast<std::size_t>(vertices.rows()))
        throw std::invalid_argument("Independent intrinsic heat exceeds 30 million source-vertex products; use the default heat solver or a smaller mesh/source set");
    const double scale=normalize_heat_mesh(mesh,vertices,false);
    Heat::Surface_mesh_geodesic_distances_3<Mesh,Heat::Intrinsic_Delaunay> method(mesh);
    auto native=mesh.add_property_map<Mesh::Vertex_index,double>("v:intrinsic_heat").first;
    Eigen::VectorXd result=Eigen::VectorXd::Constant(vertices.rows(),std::numeric_limits<double>::infinity());
    for (const int source:sources) {
        const auto start=Mesh::Vertex_index(source);
        method.clear_sources();
        method.add_source(start);
        method.estimate_geodesic_distances(native);
        if (native[start]!=0.)
            throw std::runtime_error("CGAL intrinsic single-source heat lost its exact source zero");
        // 不调用 CGAL 的联合多源模式：它把势函数折叠到源值集，违反距离语义。
        for (auto v:mesh.vertices()) {
            const double distance=native[v];
            if (!std::isfinite(distance) || distance<0.)
                throw std::runtime_error("CGAL returned an invalid intrinsic heat distance");
            result(v.idx())=(std::min)(result(v.idx()),distance);
        }
    }
    result*=scale;
    if (!result.allFinite())
        throw std::overflow_error("Intrinsic distances are not representable in float64");
    for (Eigen::Index i=0;i<result.size();++i)
        if ((result(i)==0.)!=sources.contains(static_cast<int>(i)))
            throw std::runtime_error("Rounded intrinsic heat zero is inconsistent with the source set");
    return result;
}

// Mesh 与属性图在分解求解器之前建立、之后销毁。CGAL 源点编辑直接
// 使用原生增删接口，不重建内蕴剖分、质量矩阵或分解。
class Native_heat_solver {
    using Direct=Heat::Surface_mesh_geodesic_distances_3<Mesh,Heat::Direct>;
    using Intrinsic=Heat::Surface_mesh_geodesic_distances_3<Mesh,Heat::Intrinsic_Delaunay>;
    Mesh mesh_;
    double scale_;
    Mesh::Property_map<Mesh::Vertex_index,double> distances_;
    std::variant<std::unique_ptr<Direct>,std::unique_ptr<Intrinsic>> method_;
    std::set<int> sources_;
    std::mutex mutex_;

    template<typename Fn>
    decltype(auto) visit(Fn f) {
        return std::visit([&](auto& method)->decltype(auto){return f(*method);},method_);
    }

    std::unique_lock<std::mutex> lock() {
        std::unique_lock guard(mutex_,std::try_to_lock);
        if (!guard.owns_lock()) throw std::runtime_error("Native heat solver is already running");
        return guard;
    }
public:
    Native_heat_solver(VRef vertices,FRef faces,bool intrinsic,bool mollify)
        : mesh_(heat_mesh(vertices,faces,mollify&&intrinsic)),
          scale_(normalize_heat_mesh(mesh_,vertices,mollify&&intrinsic)),
          distances_(mesh_.add_property_map<Mesh::Vertex_index,double>("v:native_heat").first) {
        if (mollify && !intrinsic)
            throw std::invalid_argument("Only intrinsic Delaunay supports degenerate-face mollification");
        nb::gil_scoped_release release;
        if (intrinsic) method_.emplace<1>(std::make_unique<Intrinsic>(mesh_));
        else method_.emplace<0>(std::make_unique<Direct>(mesh_));
    }

    void set_sources(Eigen::Ref<const Eigen::VectorXi> rows) {
        const auto guard=lock();
        const auto desired=heat_sources(rows,mesh_.number_of_vertices());
        visit([&](auto& method) {
            for (int source:sources_)
                if (!desired.contains(source)) method.remove_source(Mesh::Vertex_index(source));
            for (int source:desired)
                if (!sources_.contains(source)) method.add_source(Mesh::Vertex_index(source));
        });
        sources_=desired;
    }

    void add_sources(Eigen::Ref<const Eigen::VectorXi> rows) {
        const auto guard=lock();
        const auto added=heat_sources(rows,mesh_.number_of_vertices());
        visit([&](auto& method) {
            for (int source:added)
                if (sources_.insert(source).second) method.add_source(Mesh::Vertex_index(source));
        });
    }

    void remove_sources(Eigen::Ref<const Eigen::VectorXi> rows) {
        const auto guard=lock();
        const auto removed=heat_sources(rows,mesh_.number_of_vertices());
        visit([&](auto& method) {
            for (int source:removed)
                if (sources_.erase(source)) method.remove_source(Mesh::Vertex_index(source));
        });
    }

    Eigen::VectorXi get_sources() {
        const auto guard=lock();
        Eigen::VectorXi result(sources_.size());
        Eigen::Index i=0;
        for (int source:sources_) result(i++)=source;
        return result;
    }

    Eigen::VectorXd get_distances(bool joint) {
        const auto guard=lock();
        const auto n=mesh_.number_of_vertices();
        if (sources_.empty()) throw std::invalid_argument("Native heat requires at least one source");
        if (sources_.size()>1 && !joint)
            throw std::invalid_argument("Native joint multisource heat requires joint=True");
        if (sources_.size()==n) return Eigen::VectorXd::Zero(n).eval();
        if (sources_.size()>allowed_source_vertex_products/n)
            throw std::invalid_argument("Native heat exceeds 30 million source-vertex products");
        nb::gil_scoped_release release;
        visit([&](auto& method){method.estimate_geodesic_distances(distances_);});
        Eigen::VectorXd result(n);
        for (auto v:mesh_.vertices()) {
            const auto raw=distances_[v];
            const auto distance=raw*scale_;
            if (!std::isfinite(distance) || distance<0. ||
                (sources_.contains(static_cast<int>(v.idx())) && distance!=0.) ||
                (sources_.size()==1 && !sources_.contains(static_cast<int>(v.idx())) && distance==0.))
                throw std::runtime_error("CGAL returned an invalid native heat distance");
            result(v.idx())=distance;
        }
        return result;
    }
};
}

NB_MODULE(_intrinsic_heat_geodesics,m)
{
    m.def("estimate",&estimate,nb::call_guard<nb::gil_scoped_release>());
    nb::class_<Native_heat_solver>(m,"_NativeHeatGeodesicSolver")
        .def(nb::init<VRef,FRef,bool,bool>())
        .def("set_sources",&Native_heat_solver::set_sources)
        .def("add_sources",&Native_heat_solver::add_sources)
        .def("remove_sources",&Native_heat_solver::remove_sources)
        .def("get_sources",&Native_heat_solver::get_sources)
        .def("get_distances",&Native_heat_solver::get_distances);
}
