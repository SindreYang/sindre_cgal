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
using Regular = CGAL::Regular_triangulation_2<Kernel, Tds>;

// Alpha_shape_2(Dt&) 调用 Dt::swap。6.2.1 的 Regular 仅继承
// Triangulation_2::swap，后者没搬运 Regular 的隐藏点计数。
// 使用原生复制/清空保留真实 TDS 及隐藏点链，不从坐标重建。
struct Triangulation : Regular {
    void swap(Triangulation& other)
    {
        if (this == &other) return;
        if (dimension() < 0) {
            Regular::operator=(other);
            other.clear();
            return;
        }
        const Regular old(*this);
        Regular::operator=(other);
        static_cast<Regular&>(other) = old;
    }
};

using Weights = Eigen::Ref<const Eigen::VectorXd>;
using Query = AlphaShape2Query<Triangulation>;

// 等量平移所有权重和幂阈值，避免有效负临界值与 CGAL 2D 的内部负哨兵碰撞。
auto indexed_sites(Points points, Weights weights)
{
    if (points.cols() != 2 || points.rows() < 3 || !points.allFinite() ||
        points.rows() >= (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected at least three finite Nx2 points with 32-bit row indices");
    }
    if (weights.size() != points.rows() || !weights.allFinite()) {
        throw std::invalid_argument("Expected one finite weight per point");
    }
    const Kernel::FT shift((std::max)(0.0, weights.maxCoeff()));
    std::vector<std::pair<Kernel::Weighted_point_2, int>> indexed;
    indexed.reserve(points.rows());
    {
        std::set<Kernel::Point_2> seen;
        for (Eigen::Index i = 0; i < points.rows(); ++i) {
            const Kernel::Point_2 p(points(i, 0), points(i, 1));
            if (!seen.insert(p).second) {
                throw std::invalid_argument("Duplicate points are not supported");
            }
            indexed.emplace_back(Kernel::Weighted_point_2(p, Kernel::FT(weights[i]) - shift), static_cast<int>(i));
        }
    }
    return std::pair{std::move(indexed), shift};
}

// 原生状态连同阈值移位和输入行数一起传递。
struct WeightedAlphaTriangulation2 {
    Triangulation dt;
    Kernel::FT shift{0};
    Eigen::Index count;

    WeightedAlphaTriangulation2(Points points, Weights weights) : count(points.rows())
    {
        auto indexed = indexed_sites(points, weights);
        shift = std::move(indexed.second);
        dt.insert(indexed.first.begin(), indexed.first.end());
    }

    Indices get_triangulation() const { return source_faces(dt); }
};

struct WeightedAlphaShape2 : Query
{
    WeightedAlphaShape2(Points points, Weights weights) { rebuild(points, weights); }
    explicit WeightedAlphaShape2(const WeightedAlphaTriangulation2& input)
        : Query(input.dt, input.count, input.shift) {}

    void rebuild(Points points, Weights weights)
    {
        const auto [indexed, shift] = indexed_sites(points, weights);
        rebuild_indexed(indexed, shift);
    }
};
} // namespace

NB_MODULE(_weighted_alpha_shape_2, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<WeightedAlphaTriangulation2>(m, "WeightedAlphaTriangulation2")
        .def(nb::init<alpha_shape_2::Points, Weights>(), "points"_a, "weights"_a)
        .def("get_triangulation", &WeightedAlphaTriangulation2::get_triangulation);
    nb::class_<WeightedAlphaShape2>(m, "WeightedAlphaShape2")
        .def(nb::init<alpha_shape_2::Points, Weights>(), "points"_a, "weights"_a)
        .def(nb::init<const WeightedAlphaTriangulation2&>(), "triangulation"_a)
        .def("get_shape", [](WeightedAlphaShape2& s, double a, bool r) { return s.get_shape(a, r); }, "alpha"_a, "regularized"_a)
        .def("get_hidden_vertices", [](const WeightedAlphaShape2& s) { return s.get_hidden_vertices(); })
        .def("get_critical_alphas", [](const WeightedAlphaShape2& s) { return s.get_critical_alphas(); })
        .def("rebuild", &WeightedAlphaShape2::rebuild, "points"_a, "weights"_a)
        .def("get_triangulation", [](const WeightedAlphaShape2& s) { return s.get_triangulation(); })
        .def("classify_points", [](WeightedAlphaShape2& s, Points p, double a, bool r) { return s.classify_points(p, a, r); },
             "points"_a, "alpha"_a, "regularized"_a)
        .def("classify_simplices", [](WeightedAlphaShape2& s, const Indices& ids, double a, bool r) { return s.classify_simplices(ids, a, r); },
             "vertices"_a, "alpha"_a, "regularized"_a)
        .def("get_spectrum_entry", [](const WeightedAlphaShape2& s, double a, const std::string& method) { return s.get_spectrum_entry(a, method); },
             "alpha"_a, "method"_a)
        .def("get_solid_component_count", [](const WeightedAlphaShape2& s, double a) { return s.get_solid_component_count(a); }, "alpha"_a)
        .def("get_optimal_alpha", [](const WeightedAlphaShape2& s, unsigned n) { return s.get_optimal_alpha(n); }, "count"_a);
}
