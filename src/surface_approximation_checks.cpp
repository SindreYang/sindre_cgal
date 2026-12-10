// 验证 VSA 的输入和返回到 NumPy 的实际几何。
#include "surface_approximation_contract.h"
#include <CGAL/boost/graph/border.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <iterator>

namespace surface_approximation {
namespace {
namespace PMP=CGAL::Polygon_mesh_processing;

Topology validate_mesh(Mesh& mesh)
{
    for (auto v : mesh.vertices())
        if (mesh.halfedge(v)==Mesh::null_halfedge())
            throw std::invalid_argument("Variational approximation requires no isolated vertices");
    std::vector<Mesh::Halfedge_index> umbrellas;
    PMP::non_manifold_vertices(mesh,std::back_inserter(umbrellas));
    if (!umbrellas.empty())
        throw std::invalid_argument("Variational approximation requires manifold vertices");
    auto component_map=mesh.add_property_map<Mesh::Face_index,std::size_t>("f:component").first;
    if (PMP::connected_components(mesh,component_map)!=1)
        throw std::invalid_argument("Variational approximation requires one face-connected component");
    mesh.remove_property_map(component_map);
    if (PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Variational approximation requires a surface without intersections");
    std::vector<Mesh::Halfedge_index> boundaries;
    CGAL::extract_boundary_cycles(mesh,std::back_inserter(boundaries));
    return {boundaries.size(),static_cast<std::ptrdiff_t>(mesh.number_of_vertices())
                              -static_cast<std::ptrdiff_t>(mesh.number_of_edges())
                              +static_cast<std::ptrdiff_t>(mesh.number_of_faces())};
}
}

Mesh validate_input(VRef v,FRef f,Topology& topology)
{
    if (f.rows()==0)
        throw std::invalid_argument("Variational approximation requires a nonempty surface");
    auto mesh=mesh_query::make_query_mesh(v,f);
    topology=validate_mesh(mesh);
    if (topology.boundary_loops==0 && !PMP::is_outward_oriented(mesh))
        throw std::invalid_argument("Closed input surfaces must be outward oriented");
    return mesh;
}

Status validate_output(VRef v,Faces& f,const Topology& original)
{
    if (f.rows()==0 || v.rows()==0)
        return INVALID_OUTPUT;
    try {
        auto mesh=mesh_query::make_query_mesh(v,f);
        const auto topology=validate_mesh(mesh);
        if (topology!=original)
            return DIFFERENT_TOPOLOGY;
        if (topology.boundary_loops==0 && !PMP::is_outward_oriented(mesh))
            f.col(0).swap(f.col(1));
    } catch (const std::invalid_argument&) {
        return INVALID_OUTPUT;
    }
    return READY;
}
}
