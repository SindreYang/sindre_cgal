// 加权与非加权二维 Alpha Shape 共用的查询和输出。
#pragma once
#include "compas.h"

#include <CGAL/Alpha_shape_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <memory>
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

// 原生 Alpha 区间和剖分只需计算一次。
template<class Triangulation>
class AlphaShape2Query
{
    using Shape = CGAL::Alpha_shape_2<Triangulation>;
    std::unique_ptr<Shape> shape_;
    std::size_t input_count_;
    const Kernel::FT shift_;
    Eigen::VectorXi hidden_;

public:
    AlphaShape2Query(Triangulation dt, Eigen::Index input_count, Kernel::FT shift = Kernel::FT(0))
        : input_count_(static_cast<std::size_t>(input_count)), shift_(std::move(shift))
    {
        if (dt.dimension() != 2) {
            throw std::invalid_argument("Visible points must not be collinear");
        }
        std::vector<bool> visible(input_count_, false);
        for (auto v = dt.finite_vertices_begin(); v != dt.finite_vertices_end(); ++v) {
            const int id = v->info();
            if (id < 0 || static_cast<std::size_t>(id) >= input_count_ || visible[id]) {
                throw std::runtime_error("Invalid triangulation source index");
            }
            visible[id] = true;
        }
        hidden_.resize(input_count_ - dt.number_of_vertices());
        Eigen::Index cursor = 0;
        for (std::size_t id = 0; id < input_count_; ++id) {
            if (!visible[id]) {
                hidden_[cursor++] = static_cast<int>(id);
            }
        }
        shape_ = std::make_unique<Shape>(dt);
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

