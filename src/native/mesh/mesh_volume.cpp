// 封闭流形壳体的原生 CGAL 体域判定；不调整网格绕序。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <iterator>
#include <vector>

namespace {
namespace PMP = CGAL::Polygon_mesh_processing;

// 保证进入体域谓词前满足上游要求，不接受需要修复的输入。
bool bounds_volume(mesh_query::VRef vertices, mesh_query::FRef faces)
{
    const auto mesh = mesh_query::make_query_mesh(vertices, faces);
    if (mesh.number_of_faces() == 0 || !CGAL::is_closed(mesh))
        throw std::invalid_argument("Volume query requires a nonempty closed triangle mesh");
    for (auto v : mesh.vertices()) {
        if (mesh.is_isolated(v))
            throw std::invalid_argument("Volume query does not allow isolated vertices");
    }
    std::vector<mesh_query::Mesh::Halfedge_index> nonmanifold;
    PMP::non_manifold_vertices(mesh, std::back_inserter(nonmanifold));
    if (!nonmanifold.empty())
        throw std::invalid_argument("Volume query requires a manifold triangle mesh");
    if (PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Volume query does not allow self-intersections");
    return PMP::does_bound_a_volume(mesh);
}
} // namespace

NB_MODULE(_mesh_volume, m)
{
    m.def("has_volume_boundary", &bounds_volume, "vertices"_a, "faces"_a,
          nb::call_guard<nb::gil_scoped_release>(),
          "判断现有绕序是否围成 CGAL 体域，不修复输入。");
}
