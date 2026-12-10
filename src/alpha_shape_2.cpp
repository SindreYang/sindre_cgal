// CGAL 二维 Alpha Shape 的非加权 Delaunay 输入。
#include "alpha_shape_2_common.h"
#include <CGAL/Alpha_shape_face_base_2.h>
#include <CGAL/Alpha_shape_vertex_base_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>

namespace {
using namespace alpha_shape_2;
using Info = CGAL::Triangulation_vertex_base_with_info_2<int, Kernel>;
using Vertex = CGAL::Alpha_shape_vertex_base_2<Kernel, Info>;
using Face = CGAL::Alpha_shape_face_base_2<Kernel>;
using Tds = CGAL::Triangulation_data_structure_2<Vertex, Face>;
using Triangulation = CGAL::Delaunay_triangulation_2<Kernel, Tds>;

Triangulation make_triangulation(Points points)
{
    if (points.cols() != 2 || points.rows() < 3 || !points.allFinite() ||
        points.rows() >= (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected at least three finite Nx2 points with 32-bit row indices");
    }
    std::vector<std::pair<Kernel::Point_2, int>> indexed;
    indexed.reserve(points.rows());
    for (Eigen::Index i = 0; i < points.rows(); ++i) {
        indexed.emplace_back(Kernel::Point_2(points(i, 0), points(i, 1)), static_cast<int>(i));
    }
    Triangulation dt;
    dt.insert(indexed.begin(), indexed.end());
    if (dt.number_of_vertices() != static_cast<std::size_t>(points.rows())) {
        throw std::invalid_argument("Duplicate points are not supported");
    }
    return dt;
}

using Query = AlphaShape2Query<Triangulation>;
struct AlphaShape2 : Query
{
    explicit AlphaShape2(Points points) : Query(make_triangulation(points), points.rows()) {}
};
} // namespace

NB_MODULE(_alpha_shape_2, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<AlphaShape2>(m, "AlphaShape2")
        .def(nb::init<alpha_shape_2::Points>(), "points"_a)
        .def("get_shape", [](AlphaShape2& s, double a, bool r) { return s.get_shape(a, r); }, "alpha"_a, "regularized"_a)
        .def("get_hidden_vertices", [](const AlphaShape2& s) { return s.get_hidden_vertices(); })
        .def("get_critical_alphas", [](const AlphaShape2& s) { return s.get_critical_alphas(); });
}
