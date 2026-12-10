// 校验有限、闭合、单连通组件的定向三角壳，不修改输入。
#include "volume_meshing_input.h"
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <iterator>
#include <vector>

namespace volume_meshing {
compas::Mesh checked_boundary(mesh_query::VRef V, mesh_query::FRef F)
{
    namespace PMP = CGAL::Polygon_mesh_processing;
    if (V.rows() < 4 || F.rows() < 4)
        throw std::invalid_argument("Mesh_3 requires a nonempty closed triangle shell");
    auto mesh = mesh_query::make_query_mesh(V,F);
    if (!CGAL::is_closed(mesh))
        throw std::invalid_argument("Mesh_3 requires a closed triangle shell");
    for (auto v : mesh.vertices())
        if (mesh.is_isolated(v))
            throw std::invalid_argument("Isolated input vertex");
    std::vector<compas::Mesh::Halfedge_index> non_manifold;
    PMP::non_manifold_vertices(mesh, std::back_inserter(non_manifold));
    if (!non_manifold.empty())
        throw std::invalid_argument("Nonmanifold boundary vertex");
    auto components = mesh.add_property_map<compas::Mesh::Face_index,int>("f:component_number", -1).first;
    if (PMP::connected_components(mesh, components) != 1)
        throw std::invalid_argument("Expected one connected outer shell without cavities");
    mesh.remove_property_map(components);
    if (PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Input triangle shell intersects itself");
    if (!PMP::is_outward_oriented(mesh))
        throw std::invalid_argument("Expected outward-oriented triangle shell");
    return mesh;
}
}
