// CGAL 加权三维 Alpha Shape 的正则四面体剖分输入。
#include "alpha_shape_3_common.h"
#include <CGAL/Alpha_shape_cell_base_3.h>
#include <CGAL/Alpha_shape_vertex_base_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Regular_triangulation_cell_base_3.h>
#include <CGAL/Regular_triangulation_vertex_base_3.h>
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#include <set>

namespace {
using namespace alpha_shape_3;
using RegVertex = CGAL::Regular_triangulation_vertex_base_3<Kernel>;
using Info = CGAL::Triangulation_vertex_base_with_info_3<int, Kernel, RegVertex>;
using Vertex = CGAL::Alpha_shape_vertex_base_3<Kernel, Info, CGAL::Tag_false, CGAL::Tag_true>;
using RegCell = CGAL::Regular_triangulation_cell_base_3<Kernel>;
using Cell = CGAL::Alpha_shape_cell_base_3<Kernel, RegCell, CGAL::Tag_false, CGAL::Tag_true>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, Cell>;
using Triangulation = CGAL::Regular_triangulation_3<Kernel, Tds>;
using Weights = Eigen::Ref<const Eigen::VectorXd>;

// 权重与原 XYZ 矩阵使用相同的输入行号。
Triangulation make_triangulation(Points points, Weights weights)
{
    if (points.cols() != 3 || points.rows() < 4 || !points.allFinite() ||
        points.rows() >= (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected at least four finite Nx3 points with 32-bit row indices");
    }
    if (weights.size() != points.rows() || !weights.allFinite()) {
        throw std::invalid_argument("Expected one finite weight per point");
    }
    std::vector<std::pair<Kernel::Weighted_point_3, int>> indexed;
    indexed.reserve(points.rows());
    {
        std::set<Kernel::Point_3> seen;
        for (Eigen::Index i = 0; i < points.rows(); ++i) {
            const Kernel::Point_3 p(points(i, 0), points(i, 1), points(i, 2));
            if (!seen.insert(p).second) {
                throw std::invalid_argument("Duplicate points are not supported");
            }
            indexed.emplace_back(Kernel::Weighted_point_3(p, weights[i]), static_cast<int>(i));
        }
    }
    Triangulation dt;
    dt.insert(indexed.begin(), indexed.end());
    return dt;
}

using Query = AlphaShape3Query<Triangulation>;
struct WeightedAlphaShape3 : Query
{
    WeightedAlphaShape3(Points points, Weights weights) : Query(make_triangulation(points, weights), points.rows()) {}
};
} // namespace

NB_MODULE(_weighted_alpha_shape_3, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<WeightedAlphaShape3>(m, "WeightedAlphaShape3")
        .def(nb::init<alpha_shape_3::Points, Weights>(), "points"_a, "weights"_a)
        .def("get_shape", [](const WeightedAlphaShape3& s, double alpha, bool regularized) { return s.get_shape(alpha, regularized); }, "alpha"_a, "regularized"_a)
        .def("get_hidden_vertices", [](const WeightedAlphaShape3& s) { return s.get_hidden_vertices(); })
        .def("get_critical_alphas", [](const WeightedAlphaShape3& s) { return s.get_critical_alphas(); })
        .def("classify_points", [](const WeightedAlphaShape3& s, alpha_shape_3::Points p, double a) { return s.classify_points(p, a); },
             "points"_a, "alpha"_a)
        .def("classify_simplices", [](const WeightedAlphaShape3& s, const alpha_shape_3::Matrix& ids, double a) { return s.classify_simplices(ids, a); },
             "vertices"_a, "alpha"_a)
        .def("get_solid_component_count", [](const WeightedAlphaShape3& s, double a) { return s.get_solid_component_count(a); }, "alpha"_a)
        .def("get_optimal_alpha", [](const WeightedAlphaShape3& s, unsigned n) { return s.get_optimal_alpha(n); }, "count"_a)
        .def("get_filtration", [](const WeightedAlphaShape3& s) { return s.get_filtration(); })
        .def("get_status_intervals", [](const WeightedAlphaShape3& s, const alpha_shape_3::Matrix& ids) { return s.get_status_intervals(ids); },
             "vertices"_a);
}
