// CGAL 二维 Alpha Shape 的非加权 Delaunay 输入。
#include "alpha_shape_2_common.h"
#include <CGAL/Alpha_shape_face_base_2.h>
#include <CGAL/Alpha_shape_vertex_base_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <set>

namespace {
using namespace alpha_shape_2;
using Info = CGAL::Triangulation_vertex_base_with_info_2<int, Kernel>;
using Vertex = CGAL::Alpha_shape_vertex_base_2<Kernel, Info>;
using Face = CGAL::Alpha_shape_face_base_2<Kernel>;
using Tds = CGAL::Triangulation_data_structure_2<Vertex, Face>;
using Triangulation = CGAL::Delaunay_triangulation_2<Kernel, Tds>;

auto indexed_sites(Points points)
{
    if (points.cols() != 2 || points.rows() < 3 || !points.allFinite() ||
        points.rows() >= (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected at least three finite Nx2 points with 32-bit row indices");
    }
    std::vector<std::pair<Kernel::Point_2, int>> indexed;
    indexed.reserve(points.rows());
    std::set<Kernel::Point_2> seen;
    for (Eigen::Index i = 0; i < points.rows(); ++i) {
        const Kernel::Point_2 p(points(i, 0), points(i, 1));
        if (!seen.insert(p).second) throw std::invalid_argument("Duplicate points are not supported");
        indexed.emplace_back(p, static_cast<int>(i));
    }
    return indexed;
}

Triangulation make_triangulation(Points points)
{
    const auto indexed = indexed_sites(points);
    Triangulation dt;
    dt.insert(indexed.begin(), indexed.end());
    if (dt.number_of_vertices() != static_cast<std::size_t>(points.rows())) {
        throw std::invalid_argument("Duplicate points are not supported");
    }
    return dt;
}

// 可独立存在、可重复用于 Alpha Shape 的同型原生剖分。
struct AlphaTriangulation2 {
    Triangulation dt;
    Eigen::Index count;

    explicit AlphaTriangulation2(Points points)
        : dt(make_triangulation(points)), count(points.rows()) {}

    Indices get_triangulation() const { return source_faces(dt); }
};

using Query = AlphaShape2Query<Triangulation>;
struct AlphaShape2 : Query
{
    explicit AlphaShape2(Points points) : Query(make_triangulation(points), points.rows()) {}
    explicit AlphaShape2(const AlphaTriangulation2& input) : Query(input.dt, input.count) {}
    void rebuild(Points points) { rebuild_indexed(indexed_sites(points), Kernel::FT(0)); }
};
} // namespace

NB_MODULE(_alpha_shape_2, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<AlphaTriangulation2>(m, "AlphaTriangulation2")
        .def(nb::init<alpha_shape_2::Points>(), "points"_a)
        .def("get_triangulation", &AlphaTriangulation2::get_triangulation);
    nb::class_<AlphaShape2>(m, "AlphaShape2")
        .def(nb::init<alpha_shape_2::Points>(), "points"_a)
        .def(nb::init<const AlphaTriangulation2&>(), "triangulation"_a)
        .def("get_shape", [](AlphaShape2& s, double a, bool r) { return s.get_shape(a, r); }, "alpha"_a, "regularized"_a)
        .def("get_hidden_vertices", [](const AlphaShape2& s) { return s.get_hidden_vertices(); })
        .def("get_critical_alphas", [](const AlphaShape2& s) { return s.get_critical_alphas(); })
        .def("rebuild", &AlphaShape2::rebuild, "points"_a)
        .def("get_triangulation", [](const AlphaShape2& s) { return s.get_triangulation(); })
        .def("classify_points", [](AlphaShape2& s, Points p, double a, bool r) { return s.classify_points(p, a, r); },
             "points"_a, "alpha"_a, "regularized"_a)
        .def("classify_simplices", [](AlphaShape2& s, const Indices& ids, double a, bool r) { return s.classify_simplices(ids, a, r); },
             "vertices"_a, "alpha"_a, "regularized"_a)
        .def("get_spectrum_entry", [](const AlphaShape2& s, double a, const std::string& method) { return s.get_spectrum_entry(a, method); },
             "alpha"_a, "method"_a)
        .def("get_solid_component_count", [](const AlphaShape2& s, double a) { return s.get_solid_component_count(a); }, "alpha"_a)
        .def("get_optimal_alpha", [](const AlphaShape2& s, unsigned n) { return s.get_optimal_alpha(n); }, "count"_a);
}
