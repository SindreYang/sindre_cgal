// 径向投影的本征球面 Delaunay；区分真实三角面与补拓扑幽灵面。
#include "compas.h"
#include <CGAL/Delaunay_triangulation_on_sphere_2.h>
#include <CGAL/Projection_on_sphere_traits_3.h>
#include <limits>
#include <map>

namespace {
using K = compas::Kernel;
using Traits = CGAL::Projection_on_sphere_traits_3<K>;
using Triangulation = CGAL::Delaunay_triangulation_on_sphere_2<Traits>;
using Matrix = compas::RowMatrixXd;
using Indices = compas::RowMatrixXi;

std::tuple<Matrix, Indices, Indices> triangulate(const Matrix& rows, const Matrix& center, double radius)
{
    if (rows.cols() != 3 || rows.rows() < 4 ||
        rows.rows() > std::numeric_limits<int>::max() / 2 || !rows.allFinite())
        throw std::invalid_argument("Expected a finite Nx3 array with at least four points");
    if (center.rows() != 1 || center.cols() != 3 || !center.allFinite() ||
        !(radius > 0) || !std::isfinite(radius))
        throw std::invalid_argument("Expected finite center and positive finite radius");

    const Traits traits(K::Point_3(0, 0, 0), 1);
    const auto project = traits.construct_point_on_sphere_2_object();
    Triangulation tri(traits);
    Matrix projected(rows.rows(), 3);
    std::map<Triangulation::Vertex_handle, int> original;
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        const Eigen::RowVector3d v = rows.row(i) - center.row(0);
        const double scale = v.cwiseAbs().maxCoeff();
        if (!(scale > 0 && std::isfinite(scale)))
            throw std::invalid_argument("Point at center or direction exceeds float64 range");
        const Eigen::RowVector3d local = v / scale;
        const Eigen::RowVector3d n = local.normalized();
        const auto vh = tri.insert(project(K::Point_3(n.x(), n.y(), n.z())));
        if (vh == Triangulation::Vertex_handle{} || !original.emplace(vh, static_cast<int>(i)).second)
            throw std::invalid_argument("Duplicate or too-close radial directions for CGAL sphere kernel");
        projected.row(i) = n * radius + center.row(0);
        if (!projected.row(i).allFinite())
            throw std::overflow_error("Projected coordinates exceed float64 range");
        const Eigen::RowVector3d output_direction = (projected.row(i) - center.row(0)) / radius;
        if (!output_direction.allFinite() || (output_direction - n).cwiseAbs().maxCoeff() > 1e-8)
            throw std::overflow_error("Sphere projection lost precision after float64 conversion");
    }
    if (tri.dimension() != 2 || tri.number_of_vertices() != static_cast<std::size_t>(rows.rows()))
        throw std::invalid_argument("Directions do not form a nondegenerate spherical triangulation");
    if (!tri.is_valid()) throw std::runtime_error("CGAL spherical topology validation failed");

    Indices solid(tri.number_of_solid_faces(), 3), ghost(tri.number_of_ghost_faces(), 3);
    Eigen::Index s = 0, g = 0;
    for (const auto& face : tri.all_face_handles()) {
        auto target = tri.is_ghost(face) ? ghost.row(g++) : solid.row(s++);
        for (int j = 0; j < 3; ++j) target(j) = original.at(face->vertex(j));
    }
    return {std::move(projected), std::move(solid), std::move(ghost)};
}
}

NB_MODULE(_spherical_triangulation, m)
{
    m.def("triangulate", &triangulate, "points"_a, "center"_a, "radius"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
