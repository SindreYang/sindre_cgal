// CGAL 非加权三维 Alpha Shape 的 Delaunay 输入。
#include "alpha_shape_3_common.h"
#include <CGAL/Alpha_shape_cell_base_3.h>
#include <CGAL/Alpha_shape_vertex_base_3.h>
#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/Triangulation_vertex_base_with_info_3.h>

namespace {
using namespace alpha_shape_3;
using Info = CGAL::Triangulation_vertex_base_with_info_3<int, Kernel>;
using Vertex = CGAL::Alpha_shape_vertex_base_3<Kernel, Info>;
using Cell = CGAL::Alpha_shape_cell_base_3<Kernel>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, Cell>;
using Triangulation = CGAL::Delaunay_triangulation_3<Kernel, Tds>;

// 校验并按原行号建立非加权 Delaunay 剖分。
Triangulation make_triangulation(Points points)
{
    if (points.cols() != 3 || points.rows() < 4 || !points.allFinite() ||
        points.rows() >= (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected at least four finite Nx3 points with 32-bit row indices");
    }
    std::vector<std::pair<Kernel::Point_3, int>> indexed;
    indexed.reserve(points.rows());
    for (Eigen::Index i = 0; i < points.rows(); ++i) {
        indexed.emplace_back(Kernel::Point_3(points(i, 0), points(i, 1), points(i, 2)), static_cast<int>(i));
    }
    Triangulation dt;
    dt.insert(indexed.begin(), indexed.end());
    if (dt.number_of_vertices() != static_cast<std::size_t>(points.rows())) {
        throw std::invalid_argument("Duplicate points are not supported");
    }
    return dt;
}

using Query = AlphaShape3Query<Triangulation>;
struct AlphaShape3 : Query
{
    explicit AlphaShape3(Points points) : Query(make_triangulation(points), points.rows()) {}
};
} // namespace

NB_MODULE(_alpha_shape_3, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<AlphaShape3>(m, "AlphaShape3")
        .def(nb::init<alpha_shape_3::Points>(), "points"_a)
        .def("get_shape", [](const AlphaShape3& s, double alpha, bool regularized) { return s.get_shape(alpha, regularized); }, "alpha"_a, "regularized"_a)
        .def("get_hidden_vertices", [](const AlphaShape3& s) { return s.get_hidden_vertices(); })
        .def("get_critical_alphas", [](const AlphaShape3& s) { return s.get_critical_alphas(); })
        .def("classify_points", [](const AlphaShape3& s, alpha_shape_3::Points p, double a) { return s.classify_points(p, a); },
             "points"_a, "alpha"_a)
        .def("classify_simplices", [](const AlphaShape3& s, const alpha_shape_3::Matrix& ids, double a) { return s.classify_simplices(ids, a); },
             "vertices"_a, "alpha"_a)
        .def("get_solid_component_count", [](const AlphaShape3& s, double a) { return s.get_solid_component_count(a); }, "alpha"_a)
        .def("get_optimal_alpha", [](const AlphaShape3& s, unsigned n) { return s.get_optimal_alpha(n); }, "count"_a)
        .def("get_filtration", [](const AlphaShape3& s) { return s.get_filtration(); })
        .def("get_status_intervals", [](const AlphaShape3& s, const alpha_shape_3::Matrix& ids) { return s.get_status_intervals(ids); },
             "vertices"_a);
}
