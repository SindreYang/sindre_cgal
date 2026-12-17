// 加权与非加权二维 Alpha Shape 共用的查询和输出。
#pragma once
#include "compas.h"

#include <CGAL/Alpha_shape_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <nanobind/stl/optional.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <stdexcept>
#include <vector>

namespace alpha_shape_2 {
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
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

// 外部状态和 Alpha 查询使用同一个原生三角剖分类型与原输入编号。
template<class Triangulation>
Indices source_faces(const Triangulation& dt)
{
    std::vector<std::array<int, 3>> faces;
    for (auto f = dt.finite_faces_begin(); f != dt.finite_faces_end(); ++f)
        faces.push_back({f->vertex(0)->info(), f->vertex(1)->info(), f->vertex(2)->info()});
    return to_matrix(faces);
}

// 原生 Alpha 区间和剖分只需计算一次。
template<class Triangulation>
class AlphaShape2Query
{
    using Shape = CGAL::Alpha_shape_2<Triangulation>;
    std::unique_ptr<Shape> shape_;
    using Vertex = typename Shape::Vertex_handle;
    using Face = typename Shape::Face_handle;
    using FT = typename Shape::Type_of_alpha;
    std::size_t input_count_{0};
    Kernel::FT shift_{0};
    Eigen::VectorXi hidden_;
    std::vector<Vertex> handles_;

    void install(std::unique_ptr<Shape> next, std::size_t count, const Kernel::FT& shift)
    {
        if (next->dimension() != 2)
            throw std::invalid_argument("Visible points must not be collinear");
        std::vector<Vertex> handles(count);
        std::size_t visible = 0;
        for (auto v = next->finite_vertices_begin(); v != next->finite_vertices_end(); ++v) {
            const int id = v->info();
            if (id < 0 || static_cast<std::size_t>(id) >= count || handles[id] != Vertex{})
                throw std::runtime_error("Invalid triangulation source index");
            handles[id] = v;
            ++visible;
        }
        if (visible != next->number_of_vertices())
            throw std::runtime_error("Inconsistent native visible and hidden vertex counts");
        Eigen::VectorXi hidden(count - visible);
        Eigen::Index i = 0;
        for (std::size_t id = 0; id < count; ++id)
            if (handles[id] == Vertex{}) hidden(i++) = static_cast<int>(id);
        input_count_ = count;
        shift_ = shift;
        handles_ = std::move(handles);
        hidden_ = std::move(hidden);
        shape_ = std::move(next);
    }

    FT threshold(double value) const
    {
        if (!std::isfinite(value) || value < 0)
            throw std::invalid_argument("Alpha must be finite and nonnegative (squared radius)");
        return FT(Kernel::FT(value) + shift_);
    }

    double to_user(const FT& raw) const
    {
        const double value = CGAL::to_double(raw - shift_);
        if (!std::isfinite(value)) throw std::overflow_error("A critical alpha exceeds float64 range");
        return value;
    }

    typename Shape::Point query(double x, double y) const
    {
        const Kernel::Point_2 p(x, y);
        if constexpr (Triangulation::Weighted_tag::value) return typename Shape::Point(p, -shift_);
        else return p;
    }

protected:
    AlphaShape2Query() = default;

public:
    AlphaShape2Query(Triangulation dt, Eigen::Index input_count, Kernel::FT shift = Kernel::FT(0))
    {
        if (dt.dimension() != 2) throw std::invalid_argument("Visible points must not be collinear");
        install(std::make_unique<Shape>(dt), static_cast<std::size_t>(input_count), shift);
    }

    template<class Indexed>
    void rebuild_indexed(const Indexed& points, const Kernel::FT& shift)
    {
        auto next = std::make_unique<Shape>();
        next->make_alpha_shape(points.begin(), points.end());
        install(std::move(next), points.size(), shift);
    }

    Indices get_triangulation() const
    {
        return source_faces(*shape_);
    }

    Eigen::VectorXi classify_points(Points points, double alpha, bool regularized)
    {
        if (points.cols() != 2 || !points.allFinite())
            throw std::invalid_argument("Expected finite (N,2) query points");
        auto& s = *shape_;
        const auto a = threshold(alpha);
        s.set_mode(regularized ? Shape::REGULARIZED : Shape::GENERAL);
        Eigen::VectorXi result(points.rows());
        for (Eigen::Index i = 0; i < points.rows(); ++i)
            result(i) = static_cast<int>(s.classify(query(points(i, 0), points(i, 1)), a));
        return result;
    }

    Eigen::VectorXi classify_simplices(const Indices& vertices, double alpha, bool regularized)
    {
        if (vertices.cols() < 1 || vertices.cols() > 3)
            throw std::invalid_argument("Expected one, two or three vertex IDs per simplex");
        auto& s = *shape_;
        const auto a = threshold(alpha);
        s.set_mode(regularized ? Shape::REGULARIZED : Shape::GENERAL);
        Eigen::VectorXi result(vertices.rows());
        for (Eigen::Index row = 0; row < vertices.rows(); ++row) {
            std::array<Vertex, 3> v{};
            for (Eigen::Index i = 0; i < vertices.cols(); ++i) {
                const int id = vertices(row, i);
                if (id < 0 || static_cast<std::size_t>(id) >= input_count_)
                    throw std::invalid_argument("Invalid alpha vertex ID");
                for (Eigen::Index j = 0; j < i; ++j)
                    if (vertices(row, j) == id) throw std::invalid_argument("Simplex IDs must be distinct");
                v[i] = handles_[id];
                if (vertices.cols() > 1 && v[i] == Vertex{})
                    throw std::invalid_argument("Hidden site is not a triangulation simplex vertex");
            }
            if (vertices.cols() == 1) {
                result(row) = v[0] == Vertex{} ? Shape::EXTERIOR : s.classify(v[0], a);
            } else if (vertices.cols() == 2) {
                Face f;
                int i = -1;
                if (!s.is_edge(v[0], v[1], f, i)) throw std::invalid_argument("IDs are not a triangulation edge");
                result(row) = s.classify(f, i, a);
            } else {
                Face f;
                if (!s.is_face(v[0], v[1], v[2], f)) throw std::invalid_argument("IDs are not a triangulation face");
                result(row) = s.classify(f, a);
            }
        }
        return result;
    }

    std::optional<std::tuple<int, double>> get_spectrum_entry(double alpha, const std::string& method) const
    {
        const auto& s = *shape_;
        const auto a = threshold(alpha);
        auto it = s.alpha_end();
        if (method == "find") it = s.alpha_find(a);
        else if (method == "lower_bound") it = s.alpha_lower_bound(a);
        else if (method == "upper_bound") it = s.alpha_upper_bound(a);
        else throw std::invalid_argument("Expected find, lower_bound or upper_bound");
        if (it == s.alpha_end()) return std::nullopt;
        const auto first = s.alpha_lower_bound(FT(shift_));
        const auto index = std::distance(first, it);
        if (index < 0 || index >= (std::numeric_limits<int>::max)())
            throw std::overflow_error("Alpha spectrum index is outside int32 range");
        return std::tuple{static_cast<int>(index), to_user(*it)};
    }

    std::size_t get_solid_component_count(double alpha) const
    {
        return shape_->number_of_solid_components(threshold(alpha));
    }

    std::optional<double> get_optimal_alpha(unsigned count) const
    {
        if (count == 0) throw std::invalid_argument("Desired component count must be positive");
        const auto it = shape_->find_optimal_alpha(count);
        if (it == shape_->alpha_end() || *it < FT(shift_)) return std::nullopt;
        return to_user(*it);
    }

    // 遮蔽点不进入剖分，不能混进普通模式的孤立点。
    Eigen::VectorXi get_hidden_vertices() const { return hidden_; }

    // 四组索引：三角面、正常边界边、奇异边、孤立点。
    std::tuple<Indices, Indices, Indices, Eigen::VectorXi> get_shape(double alpha, bool regularized)
    {
        if (!std::isfinite(alpha) || alpha < 0.0) {
            throw std::invalid_argument("Alpha must be finite and nonnegative (squared radius)");
        }
        auto& a = *shape_;
        a.set_mode(regularized ? Shape::REGULARIZED : Shape::GENERAL);
        a.set_alpha(typename Shape::Type_of_alpha(Kernel::FT(alpha) + shift_));

        std::vector<std::array<int, 3>> faces;
        std::vector<std::array<int, 2>> boundary, singular;
        std::vector<bool> has_edge(input_count_, false);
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
            for (auto v = a.finite_vertices_begin(); v != a.finite_vertices_end(); ++v) {
                if (!has_edge[v->info()]) {
                    isolated.push_back(v->info());
                }
            }
            std::sort(isolated.begin(), isolated.end());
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
            const auto power = *it - shift_;
            if (power < 0) {
                continue;
            }
            const double value = CGAL::to_double(power);
            if (!std::isfinite(value)) {
                throw std::overflow_error("A critical alpha exceeds float64 range");
            }
            out[i++] = value;
        }
        out.conservativeResize(i);
        return out;
    }
};
} // namespace alpha_shape_2

