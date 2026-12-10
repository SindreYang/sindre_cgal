// CGAL 内蕴 Delaunay 热法：独立求每个源的场，再取逐点最小值。
#include "checked_mesh_query.h"
#include <CGAL/Heat_method_3/Surface_mesh_geodesic_distances_3.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using Point=compas::Point;
using Vec=Eigen::Vector3d;
namespace Heat=CGAL::Heat_method_3;
namespace PMP=CGAL::Polygon_mesh_processing;

Eigen::VectorXd estimate(VRef vertices,FRef faces,Eigen::Ref<const Eigen::VectorXi> source_rows)
{
    if (faces.rows()==0 || source_rows.size()==0)
        throw std::invalid_argument("Intrinsic heat requires a nonempty triangle surface and source vertices");
    auto mesh=mesh_query::make_query_mesh(vertices,faces);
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
    std::set<int> sources;
    for (Eigen::Index i=0;i<source_rows.size();++i) {
        const int source=source_rows[i];
        if (source<0 || source>=vertices.rows())
            throw std::invalid_argument("Intrinsic heat source vertex index is out of range");
        sources.insert(source);
    }
    if (sources.size()==static_cast<std::size_t>(vertices.rows()))
        return Eigen::VectorXd::Zero(vertices.rows()).eval();

    constexpr std::size_t allowed_source_vertex_products=30'000'000;
    if (sources.size()>allowed_source_vertex_products/static_cast<std::size_t>(vertices.rows()))
        throw std::invalid_argument("Independent intrinsic heat exceeds 30 million source-vertex products; use the default heat solver or a smaller mesh/source set");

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
    for (auto f:mesh.faces()) {
        const auto h=mesh.halfedge(f);
        const Point& a=mesh.point(mesh.source(h));
        const Point& b=mesh.point(mesh.target(h));
        const Point& c=mesh.point(mesh.target(mesh.next(h)));
        if (!(CGAL::cross_product(b-a,c-a).squared_length()>(std::numeric_limits<double>::min)()))
            throw std::invalid_argument("Intrinsic heat face degenerates at the common scale");
    }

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
}

NB_MODULE(_intrinsic_heat_geodesics,m)
{
    m.def("estimate",&estimate,nb::call_guard<nb::gil_scoped_release>());
}
