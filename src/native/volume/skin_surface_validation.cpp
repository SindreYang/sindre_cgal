// 验证用户实际收到的浮点网格，并统一实体边界方向。
#include "skin_surface_validation.h"
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <iterator>
#include <stdexcept>
#include <vector>

namespace skin_surface_output {
Eigen::VectorXi validate(const compas::RowMatrixXd& vertices, compas::RowMatrixXi& faces)
{
    namespace PMP = CGAL::Polygon_mesh_processing;
    auto mesh = [&]() {
        try {
            return mesh_query::make_query_mesh(vertices,faces);
        } catch (const std::invalid_argument& e) {
            throw std::runtime_error(std::string("Invalid Skin Surface mesh: ")+e.what());
        }
    }();
    if (mesh.is_empty() || !CGAL::is_closed(mesh))
        throw std::runtime_error("Skin Surface is empty or is not closed");
    for (auto v : mesh.vertices()) {
        if (mesh.is_isolated(v)) throw std::runtime_error("Skin Surface has an isolated vertex");
    }
    std::vector<compas::Mesh::Halfedge_index> nonmanifold;
    PMP::non_manifold_vertices(mesh,std::back_inserter(nonmanifold));
    if (!nonmanifold.empty() || PMP::does_self_intersect(mesh))
        throw std::runtime_error("Skin Surface must be manifold and free of self-intersection");
    // 按实体域定向，内腔绕序与外表面相反。
    PMP::orient_to_bound_a_volume(mesh);
    if (!PMP::does_bound_a_volume(mesh))
        throw std::runtime_error("Skin Surface does not bound a valid volume");
    auto labels = mesh.add_property_map<compas::Mesh::Face_index,int>("f:component", -1).first;
    PMP::connected_components(mesh,labels);
    Eigen::VectorXi components(faces.rows());
    for (auto f : mesh.faces()) {
        int i=0;
        for (auto v : CGAL::vertices_around_face(mesh.halfedge(f),mesh))
            faces(f.idx(),i++) = static_cast<int>(v.idx());
        components(f.idx()) = labels[f];
    }
    return components;
}
}
