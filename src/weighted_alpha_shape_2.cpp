// CGAL 二维加权 Alpha Shape 的正则三角剖分输入。
#include "alpha_shape_2_common.h"
#include <CGAL/Alpha_shape_face_base_2.h>
#include <CGAL/Alpha_shape_vertex_base_2.h>
#include <CGAL/Regular_triangulation_2.h>
#include <CGAL/Regular_triangulation_face_base_2.h>
#include <CGAL/Regular_triangulation_vertex_base_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <set>

namespace {
using namespace alpha_shape_2;
using RegVertex = CGAL::Regular_triangulation_vertex_base_2<Kernel>;
using Info = CGAL::Triangulation_vertex_base_with_info_2<int, Kernel, RegVertex>;
using Vertex = CGAL::Alpha_shape_vertex_base_2<Kernel, Info>;
using RegFace = CGAL::Regular_triangulation_face_base_2<Kernel>;
using Face = CGAL::Alpha_shape_face_base_2<Kernel, RegFace>;
using Tds = CGAL::Triangulation_data_structure_2<Vertex, Face>;
using Triangulation = CGAL::Regular_triangulation_2<Kernel, Tds>;
using Weights = Eigen::Ref<const Eigen::VectorXd>;
using Query = AlphaShape2Query<Triangulation>;

struct Input
{
    Triangulation dt;
    Kernel::FT shift{0};
};

// 等量平移所有权重和幂阈值，避免有效负临界值与 CGAL 2D 的内部负哨兵碰撞。
Input prepare(Points points, Weights weights)
{
    if (points.cols() != 2 || points.rows() < 3 || !points.allFinite() ||
        points.rows() >= (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected at least three finite Nx2 points with 32-bit row indices");
    }
    if (weights.size() != points.rows() || !weights.allFinite()) {
        throw std::invalid_argument("Expected one finite weight per point");
    }
    Input out;
    out.shift = Kernel::FT((std::max)(0.0, weights.maxCoeff()));
    std::vector<std::pair<Kernel::Weighted_point_2, int>> indexed;
    indexed.reserve(points.rows());
    {
        std::set<Kernel::Point_2> seen;
        for (Eigen::Index i = 0; i < points.rows(); ++i) {
            const Kernel::Point_2 p(points(i, 0), points(i, 1));
            if (!seen.insert(p).second) {
                throw std::invalid_argument("Duplicate points are not supported");
            }
            indexed.emplace_back(Kernel::Weighted_point_2(p, Kernel::FT(weights[i]) - out.shift), static_cast<int>(i));
        }
    }
    out.dt.insert(indexed.begin(), indexed.end());
    return out;
}

struct WeightedAlphaShape2 : Query
{
    WeightedAlphaShape2(Points points, Weights weights) : WeightedAlphaShape2(prepare(points, weights), points.rows()) {}

private:
    WeightedAlphaShape2(Input input, Eigen::Index count) : Query(std::move(input.dt), count, std::move(input.shift)) {}
};
} // namespace

NB_MODULE(_weighted_alpha_shape_2, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<WeightedAlphaShape2>(m, "WeightedAlphaShape2")
        .def(nb::init<alpha_shape_2::Points, Weights>(), "points"_a, "weights"_a)
        .def("get_shape", [](WeightedAlphaShape2& s, double a, bool r) { return s.get_shape(a, r); }, "alpha"_a, "regularized"_a)
        .def("get_hidden_vertices", [](const WeightedAlphaShape2& s) { return s.get_hidden_vertices(); })
        .def("get_critical_alphas", [](const WeightedAlphaShape2& s) { return s.get_critical_alphas(); });
}
