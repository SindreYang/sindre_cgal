// CGAL 曲面网格拓扑：闭合边路径的可收缩性与最短不可收缩环。
#include "checked_mesh_query.h"
#include <CGAL/Curves_on_surface_topology.h>
#include <CGAL/Path_on_surface.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/iterator.h>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using Mesh=mesh_query::Mesh;
using Path=CGAL::Surface_mesh_topology::Path_on_surface<Mesh>;
using Topology=CGAL::Surface_mesh_topology::Curves_on_surface_topology<Mesh>;
using Ids=Eigen::VectorXi;
using MeshVertex=Mesh::Vertex_index;
using Halfedge=Mesh::Halfedge_index;
using Face=Mesh::Face_index;

Mesh validated(mesh_query::VRef v,mesh_query::FRef f)
{
    // Surface_mesh 的半边索引为 32 位，三角面数量在转换前加上界。
    if (f.rows()==0 || f.rows()>(std::numeric_limits<int>::max)()/3)
        throw std::invalid_argument("Expected a nonempty triangle mesh within halfedge capacity");
    auto mesh=mesh_query::make_query_mesh(v,f);
    if (!CGAL::is_closed(mesh))
        throw std::invalid_argument("Expected a closed oriented triangle manifold");
    for (const auto vertex:mesh.vertices())
        if (mesh.halfedge(vertex)==Mesh::null_halfedge())
            throw std::invalid_argument("Isolated mesh vertex");
    std::vector<Halfedge> bad;
    CGAL::Polygon_mesh_processing::non_manifold_vertices(mesh,std::back_inserter(bad));
    if (!bad.empty()) throw std::invalid_argument("Nonmanifold mesh vertex");

    // 每个相邻面沿共享边可达，确保底层拓扑算法处理的是单个闭曲面。
    std::vector<bool> visited(mesh.number_of_faces(),false);
    std::vector<Face> connected{*mesh.faces().begin()};
    visited[connected[0].idx()]=true;
    for (std::size_t i=0;i<connected.size();++i) {
        for (const auto h:CGAL::halfedges_around_face(mesh.halfedge(connected[i]),mesh)) {
            const auto other=mesh.face(mesh.opposite(h));
            if (!visited[other.idx()]) {
                visited[other.idx()]=true;
                connected.push_back(other);
            }
        }
    }
    if (connected.size()!=mesh.number_of_faces())
        throw std::invalid_argument("Expected one connected surface component");
    return mesh;
}

class SurfaceCycleTopology {
    Mesh mesh_;
    Topology top_;

    MeshVertex vertex(int idx) const
    {
        if (idx<0 || static_cast<std::size_t>(idx)>=mesh_.number_of_vertices())
            throw std::invalid_argument("Cycle vertex index out of range");
        return MeshVertex(static_cast<MeshVertex::size_type>(idx));
    }

public:
    SurfaceCycleTopology(mesh_query::VRef v,mesh_query::FRef f) : mesh_(validated(v,f)),top_(mesh_) {}
    SurfaceCycleTopology(const SurfaceCycleTopology&)=delete;
    SurfaceCycleTopology& operator=(const SurfaceCycleTopology&)=delete;

    bool contractible(const Ids& vertices)
    {
        if (!vertices.size() || vertices(0)!=vertices(vertices.size()-1))
            throw std::invalid_argument("An edge cycle must start and end at the same vertex");
        // 一个顶点表示停在原地的常值环。
        if (vertices.size()==1) {
            vertex(vertices(0));
            return true;
        }
        Path path(mesh_);
        for (Eigen::Index i=1;i<vertices.size();++i) {
            const auto a=vertex(vertices(i-1)), b=vertex(vertices(i));
            if (a==b) throw std::invalid_argument("Repeated adjacent vertex does not form a mesh edge");
            const auto h=mesh_.halfedge(a,b);
            if (h==Mesh::null_halfedge()) throw std::invalid_argument("Consecutive cycle vertices must share a mesh edge");
            path.push_back(h,false,false);
        }
        path.update_is_closed();
        if (!path.is_closed()) throw std::runtime_error("CGAL could not reconstruct the closed edge walk");
        return top_.is_contractible(path);
    }

    Ids shortest(int base_vertex)
    {
        if (base_vertex < -1) throw std::invalid_argument("Invalid cycle base vertex");
        const auto path=base_vertex==-1?top_.compute_edge_width():
            top_.compute_shortest_non_contractible_cycle_with_base_point(
                mesh_.opposite(mesh_.halfedge(vertex(base_vertex))));
        if (path.is_empty()) return Ids(0);
        if (!path.is_closed() || path.length()>=static_cast<std::size_t>((std::numeric_limits<int>::max)()))
            throw std::runtime_error("CGAL returned an invalid cycle");
        Ids out(path.length()+1);
        for (std::size_t i=0;i<path.length();++i) {
            const auto h=path.get_ith_real_dart(i);
            if (h==Mesh::null_halfedge()) throw std::runtime_error("CGAL returned an invalid input halfedge");
            const int from=static_cast<int>(mesh_.source(h).idx());
            if (i && from!=out(i)) throw std::runtime_error("CGAL edge cycle is not contiguous");
            out(i)=from;
            out(i+1)=static_cast<int>(mesh_.target(h).idx());
        }
        if (out(0)!=out(out.size()-1) || (base_vertex>=0 && out(0)!=base_vertex))
            throw std::runtime_error("CGAL returned a cycle with the wrong endpoints");
        return out;
    }
};
}

NB_MODULE(_surface_cycle_topology,m)
{
    nb::class_<SurfaceCycleTopology>(m,"SurfaceCycleTopology")
        .def(nb::init<mesh_query::VRef,mesh_query::FRef>(),"vertices"_a,"faces"_a)
        .def("is_contractible",&SurfaceCycleTopology::contractible,"vertices"_a)
        .def("shortest",&SurfaceCycleTopology::shortest,"base_vertex"_a);
}
