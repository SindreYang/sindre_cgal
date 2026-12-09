// CGAL 二维 Alpha Shape：构建一次 Delaunay 剖分，输出各尺度的原始点索引。
#include "compas.h"

#include <CGAL/Alpha_shape_2.h>
#include <CGAL/Alpha_shape_face_base_2.h>
#include <CGAL/Alpha_shape_vertex_base_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace {
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Info = CGAL::Triangulation_vertex_base_with_info_2<int, Kernel>;
using Vertex = CGAL::Alpha_shape_vertex_base_2<Kernel, Info>;
using Face = CGAL::Alpha_shape_face_base_2<Kernel>;
using Tds = CGAL::Triangulation_data_structure_2<Vertex, Face>;
using Triangulation = CGAL::Delaunay_triangulation_2<Kernel, Tds>;
using Shape = CGAL::Alpha_shape_2<Triangulation>;
using Points = Eigen::Ref<const compas::RowMatrixXd>;
using Indices = compas::RowMatrixXi;

template<std::size_t N>
Indices to_matrix(const std::vector<std::array<int, N>>& items)
{
    Indices matrix(items.size(), N);
    for (std::size_t i = 0; i < items.size(); ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            matrix(i, j) = items[i][j];
        }
    }
    return matrix;
}

// 原生 Alpha 区间和剖分只需计算一次。
class AlphaShape2
{
    std::unique_ptr<Shape> shape_;

public:
    explicit AlphaShape2(Points points)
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
        if (dt.dimension() != 2) {
            throw std::invalid_argument("Points must not be collinear");
        }
        shape_ = std::make_unique<Shape>(dt);
    }

    // 四组索引：三角面、正常边界边、奇异边、孤立点。
    std::tuple<Indices, Indices, Indices, Eigen::VectorXi> get_shape(double alpha, bool regularized)
    {
        if (!std::isfinite(alpha) || alpha < 0.0) {
            throw std::invalid_argument("Alpha must be finite and nonnegative (squared radius)");
        }
        auto& a = *shape_;
        a.set_mode(regularized ? Shape::REGULARIZED : Shape::GENERAL);
        a.set_alpha(Shape::Type_of_alpha(alpha));

        std::vector<std::array<int, 3>> faces;
        std::vector<std::array<int, 2>> boundary, singular;
        std::vector<bool> has_edge(a.number_of_vertices(), false);
        for (auto f = a.finite_faces_begin(); f != a.finite_faces_end(); ++f) {
            if (a.classify(f) == Shape::INTERIOR) {
                faces.push_back({f->vertex(0)->info(), f->vertex(1)->info(), f->vertex(2)->info()});
            }
        }
        for (auto e = a.finite_edges_begin(); e != a.finite_edges_end(); ++e) {
            const auto type = a.classify(*e);
            if (type == Shape::EXTERIOR) {
                continue;
            }
            const auto face = e->first;
            const auto i = e->second;
            int u = face->vertex(a.cw(i))->info(), v = face->vertex(a.ccw(i))->info();
            has_edge[u] = has_edge[v] = true;
            if (v < u) {
                std::swap(u, v);
            }
            if (type == Shape::REGULAR) {
                boundary.push_back({u, v});
            } else if (type == Shape::SINGULAR) {
                singular.push_back({u, v});
            }
        }
        std::vector<int> isolated;
        if (!regularized) {
            for (std::size_t i = 0; i < has_edge.size(); ++i) {
                if (!has_edge[i]) {
                    isolated.push_back(static_cast<int>(i));
                }
            }
        }
        std::sort(boundary.begin(), boundary.end());
        std::sort(singular.begin(), singular.end());
        Eigen::VectorXi points = Eigen::Map<Eigen::VectorXi>(isolated.data(), isolated.size());
        return {to_matrix(faces), to_matrix(boundary), to_matrix(singular), std::move(points)};
    }

    // 以 float64 预览临界值；原生判定仍使用精确值。
    Eigen::VectorXd get_critical_alphas() const
    {
        Eigen::VectorXd out(std::distance(shape_->alpha_begin(), shape_->alpha_end()));
        Eigen::Index i = 0;
        for (auto it = shape_->alpha_begin(); it != shape_->alpha_end(); ++it) {
            const double value = CGAL::to_double(*it);
            if (!std::isfinite(value)) {
                throw std::overflow_error("A critical alpha exceeds float64 range");
            }
            out[i++] = value;
        }
        return out;
    }
};
} // namespace

NB_MODULE(_alpha_shape_2, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<AlphaShape2>(m, "AlphaShape2")
        .def(nb::init<Points>(), "points"_a)
        .def("get_shape", &AlphaShape2::get_shape, "alpha"_a, "regularized"_a)
        .def("get_critical_alphas", &AlphaShape2::get_critical_alphas);
}
