// 加权与非加权 CGAL 三维 Alpha Shape 共用的查询和边界输出。
#pragma once
#include "compas.h"

#include <CGAL/Alpha_shape_3.h>
#include <CGAL/Object.h>
#include <nanobind/stl/optional.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <variant>
#include <stdexcept>
#include <vector>

namespace alpha_shape_3 {
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;

inline const Kernel::Point_3& bare_point(const Kernel::Point_3& p) { return p; }
inline Kernel::Point_3 bare_point(const Kernel::Weighted_point_3& p) { return p.point(); }
using Points = Eigen::Ref<const compas::RowMatrixXd>;
using Matrix = compas::RowMatrixXi;

template<std::size_t N>
Matrix to_matrix(const std::vector<std::array<int, N>>& rows)
{
    Matrix out(rows.size(), N);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            out(i, j) = rows[i][j];
        }
    }
    return out;
}

// 复用 Delaunay 以及计算好的 Alpha 事件，查询不修改已建立的剖分。
template<class Triangulation>
class AlphaShape3Query
{
    using Shape = CGAL::Alpha_shape_3<Triangulation>;
    using Vertex = typename Shape::Vertex_handle;
    using Cell = typename Shape::Cell_handle;
    using Edge = typename Shape::Edge;
    using Facet = typename Shape::Facet;
    using NT = typename Shape::NT;
    static constexpr bool weighted = Triangulation::Weighted_tag::value;
    std::unique_ptr<Shape> shape_;
    Eigen::VectorXi hidden_;
    std::vector<Vertex> handles_;

    static NT threshold(double alpha)
    {
        if (!std::isfinite(alpha) || (!weighted && alpha < 0.0))
            throw std::invalid_argument(weighted ? "Weighted alpha must be finite" : "Alpha must be finite and nonnegative");
        return NT(alpha);
    }

    static double to_user(const NT& value)
    {
        const double out = CGAL::to_double(value);
        if (!std::isfinite(out)) throw std::overflow_error("A critical alpha exceeds float64 range");
        return out;
    }

    template<class Ids>
    std::array<Vertex, 4> get_vertices(const Ids& ids) const
    {
        std::array<Vertex, 4> v{};
        for (Eigen::Index i = 0; i < ids.size(); ++i) {
            const int id = ids(i);
            if (id < 0 || static_cast<std::size_t>(id) >= handles_.size())
                throw std::invalid_argument("Invalid alpha vertex ID");
            for (Eigen::Index j = 0; j < i; ++j)
                if (ids(j) == id) throw std::invalid_argument("Simplex IDs must be distinct");
            v[i] = handles_[id];
            if (v[i] == Vertex{} && ids.size() > 1)
                throw std::invalid_argument("Hidden site is not a triangulation simplex vertex");
        }
        return v;
    }

    Edge get_edge(const std::array<Vertex, 4>& v) const
    {
        Cell c;
        int i = -1, j = -1;
        if (!shape_->is_edge(v[0], v[1], c, i, j)) throw std::invalid_argument("IDs are not a triangulation edge");
        return Edge(c, i, j);
    }

    Facet get_facet(const std::array<Vertex, 4>& v) const
    {
        Cell c;
        int i = -1, j = -1, k = -1;
        if (!shape_->is_facet(v[0], v[1], v[2], c, i, j, k))
            throw std::invalid_argument("IDs are not a triangulation facet");
        return Facet(c, 6 - i - j - k);
    }

    Cell get_cell(const std::array<Vertex, 4>& v) const
    {
        Cell c;
        if (!shape_->is_cell(v[0], v[1], v[2], v[3], c))
            throw std::invalid_argument("IDs are not a triangulation cell");
        return c;
    }

public:
    AlphaShape3Query(Triangulation dt, Eigen::Index requested)
    {
        if (dt.dimension() != 3) {
            throw std::invalid_argument("Visible points must span 3D and must not be coplanar");
        }
        if constexpr (weighted) {
            std::vector<bool> visible(requested, false);
            for (auto v = dt.finite_vertices_begin(); v != dt.finite_vertices_end(); ++v) {
                if (v->info() < 0 || v->info() >= requested || visible[v->info()]) {
                    throw std::runtime_error("Invalid weighted triangulation source index");
                }
                visible[v->info()] = true;
            }
            hidden_.resize(requested - static_cast<Eigen::Index>(dt.number_of_vertices()));
            Eigen::Index j = 0;
            for (Eigen::Index i = 0; i < requested; ++i) {
                if (!visible[i]) {
                    hidden_[j++] = static_cast<int>(i);
                }
            }
        }
        shape_ = std::make_unique<Shape>(dt, typename Shape::NT(0), Shape::GENERAL);
        handles_.resize(requested);
        for (auto v = shape_->finite_vertices_begin(); v != shape_->finite_vertices_end(); ++v) {
            const int id = v->info();
            if (id < 0 || id >= requested || handles_[id] != Vertex{})
                throw std::runtime_error("Invalid triangulation source index");
            handles_[id] = v;
        }
    }

    // 被其他权重点遮蔽的点不属于 Alpha 剖分，不能作为孤立点返回。
    Eigen::VectorXi get_hidden_vertices() const { return hidden_; }

    Eigen::VectorXi classify_points(Points points, double alpha) const
    {
        if (points.cols() != 3 || !points.allFinite())
            throw std::invalid_argument("Expected finite (N,3) query points");
        const auto a = threshold(alpha);
        Eigen::VectorXi result(points.rows());
        for (Eigen::Index i = 0; i < points.rows(); ++i) {
            const Kernel::Point_3 p(points(i, 0), points(i, 1), points(i, 2));
            if constexpr (weighted) result(i) = shape_->classify(typename Shape::Point(p, 0), a);
            else result(i) = shape_->classify(p, a);
        }
        return result;
    }

    Eigen::VectorXi classify_simplices(const Matrix& vertices, double alpha) const
    {
        if (vertices.cols() < 1 || vertices.cols() > 4)
            throw std::invalid_argument("Expected one to four vertex IDs per simplex");
        const auto a = threshold(alpha);
        const auto& s = *shape_;
        Eigen::VectorXi result(vertices.rows());
        for (Eigen::Index row = 0; row < vertices.rows(); ++row) {
            const auto v = get_vertices(vertices.row(row));
            if (vertices.cols() == 1)
                result(row) = v[0] == Vertex{} ? Shape::EXTERIOR : s.classify(v[0], a);
            else if (vertices.cols() == 2) result(row) = s.classify(get_edge(v), a);
            else if (vertices.cols() == 3) result(row) = s.classify(get_facet(v), a);
            else result(row) = s.classify(get_cell(v), a);
        }
        return result;
    }

    std::size_t get_solid_component_count(double alpha) const
    {
        return shape_->number_of_solid_components(threshold(alpha));
    }

    std::optional<double> get_optimal_alpha(unsigned count) const
    {
        if (count == 0) throw std::invalid_argument("Desired component count must be positive");
        const auto it = shape_->find_optimal_alpha(count);
        if (it == shape_->alpha_end()) return std::nullopt;
        return to_user(*it);
    }

    std::tuple<Matrix, Eigen::VectorXd> get_filtration() const
    {
        // 原生输出交替为 simplex CGAL::Object 和其精确临界值。
        using Item = std::variant<CGAL::Object, NT>;
        std::vector<Item> sequence;
        shape_->filtration_with_alpha_values(std::back_inserter(sequence));
        if (sequence.size() % 2) throw std::runtime_error("Invalid CGAL filtration pair count");
        using Entry = std::pair<NT, std::array<int, 5>>;
        std::vector<Entry> entries;
        entries.reserve(sequence.size() / 2);
        for (std::size_t i = 0; i < sequence.size(); i += 2) {
            const auto& object = std::get<CGAL::Object>(sequence[i]);
            const auto& alpha = std::get<NT>(sequence[i + 1]);
            std::array<int, 5> row{-1, -1, -1, -1, -1};
            if (const auto* v = CGAL::object_cast<Vertex>(&object)) row = {0, (*v)->info(), -1, -1, -1};
            else if (const auto* e = CGAL::object_cast<Edge>(&object)) {
                row = {1, e->first->vertex(e->second)->info(), e->first->vertex(e->third)->info(), -1, -1};
            } else if (const auto* f = CGAL::object_cast<Facet>(&object)) {
                row[0] = 2;
                for (int j = 1; j <= 3; ++j) row[j] = f->first->vertex((f->second + j) % 4)->info();
            } else if (const auto* cell = CGAL::object_cast<Cell>(&object)) {
                row[0] = 3;
                for (int j = 1; j <= 4; ++j) row[j] = (*cell)->vertex(j - 1)->info();
            } else throw std::runtime_error("Unknown CGAL filtration simplex");
            entries.emplace_back(alpha, row);
        }
        // 同一精确事件时让低维边界先出现，不按已舍入的临界值排序。
        std::stable_sort(entries.begin(), entries.end(), [](const Entry& a, const Entry& b) {
            if (a.first != b.first) return a.first < b.first;
            return a.second[0] < b.second[0];
        });
        std::vector<std::array<int, 5>> rows;
        rows.reserve(entries.size());
        Eigen::VectorXd values(entries.size());
        for (std::size_t i = 0; i < entries.size(); ++i) {
            values(i) = to_user(entries[i].first);
            rows.push_back(entries[i].second);
        }
        return {to_matrix(rows), std::move(values)};
    }

    std::tuple<compas::RowMatrixXd, Matrix> get_status_intervals(const Matrix& vertices) const
    {
        if (vertices.cols() != 2 && vertices.cols() != 3)
            throw std::invalid_argument("Expected edge or facet IDs");
        compas::RowMatrixXd values(vertices.rows(), 3);
        Matrix flags(vertices.rows(), 2);
        const double unset = std::numeric_limits<double>::quiet_NaN();
        for (Eigen::Index row = 0; row < vertices.rows(); ++row) {
            const auto v = get_vertices(vertices.row(row));
            const auto status = vertices.cols() == 2
                ? shape_->get_alpha_status(get_edge(v)) : shape_->get_alpha_status(get_facet(v));
            values(row, 0) = status.is_Gabriel() ? to_user(status.alpha_min()) : unset;
            values(row, 1) = to_user(status.alpha_mid());
            values(row, 2) = status.is_on_chull() ? unset : to_user(status.alpha_max());
            flags(row, 0) = status.is_Gabriel();
            flags(row, 1) = status.is_on_chull();
        }
        return {std::move(values), std::move(flags)};
    }

    // 体元为正定向，正常边界朝向其邻接体元的外侧。
    std::tuple<Matrix, Matrix, Matrix, Matrix, Eigen::VectorXi> get_shape(double alpha, bool regularized) const
    {
        if (!std::isfinite(alpha) || (!weighted && alpha < 0.0)) {
            throw std::invalid_argument(weighted ? "Weighted alpha must be finite" : "Alpha must be finite and nonnegative (squared radius)");
        }
        const auto& s = *shape_;
        const typename Shape::NT a(alpha);
        std::vector<std::array<int, 4>> cells;
        std::vector<std::array<int, 3>> boundary, isolated_faces;
        std::vector<std::array<int, 2>> isolated_edges;
        std::vector<int> isolated_vertices;

        for (auto c = s.finite_cells_begin(); c != s.finite_cells_end(); ++c) {
            if (s.classify(c, a) == Shape::INTERIOR) {
                cells.push_back({c->vertex(0)->info(), c->vertex(1)->info(), c->vertex(2)->info(), c->vertex(3)->info()});
            }
        }
        for (auto f = s.finite_facets_begin(); f != s.finite_facets_end(); ++f) {
            const auto type = s.classify(*f, a);
            if (type == Shape::REGULAR) {
                auto inner = *f;
                if (s.classify(inner.first, a) != Shape::INTERIOR) {
                    inner = s.mirror_facet(inner);
                }
                if (s.classify(inner.first, a) != Shape::INTERIOR) {
                    throw std::runtime_error("Alpha boundary facet has no adjacent interior cell");
                }
                auto c = inner.first;
                const int k = inner.second;
                const auto v0 = c->vertex((k + 1) % 4), v1 = c->vertex((k + 2) % 4), v2 = c->vertex((k + 3) % 4);
                std::array<int, 3> ids{v0->info(), v1->info(), v2->info()};
                if (CGAL::orientation(bare_point(v0->point()), bare_point(v1->point()), bare_point(v2->point()), bare_point(c->vertex(k)->point())) == CGAL::POSITIVE) {
                    std::swap(ids[1], ids[2]);
                }
                boundary.push_back(ids);
            } else if (!regularized && type == Shape::SINGULAR) {
                std::array<int, 3> ids{f->first->vertex((f->second + 1) % 4)->info(),
                                       f->first->vertex((f->second + 2) % 4)->info(),
                                       f->first->vertex((f->second + 3) % 4)->info()};
                std::sort(ids.begin(), ids.end());
                isolated_faces.push_back(ids);
            }
        }
        if (!regularized) {
            for (auto e = s.finite_edges_begin(); e != s.finite_edges_end(); ++e) {
                if (s.classify(*e, a) == Shape::SINGULAR) {
                    int x = e->first->vertex(e->second)->info(), y = e->first->vertex(e->third)->info();
                    isolated_edges.push_back({(std::min)(x, y), (std::max)(x, y)});
                }
            }
            for (auto v = s.finite_vertices_begin(); v != s.finite_vertices_end(); ++v) {
                if (s.classify(v, a) == Shape::SINGULAR) {
                    isolated_vertices.push_back(v->info());
                }
            }
            std::sort(isolated_faces.begin(), isolated_faces.end());
            std::sort(isolated_edges.begin(), isolated_edges.end());
            std::sort(isolated_vertices.begin(), isolated_vertices.end());
        }

        Eigen::VectorXi vertices = Eigen::Map<Eigen::VectorXi>(isolated_vertices.data(), isolated_vertices.size());
        return {to_matrix(cells), to_matrix(boundary), to_matrix(isolated_faces), to_matrix(isolated_edges), std::move(vertices)};
    }

    // 事件值用于选择尺度，转换成 float64 时有可能舍入。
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
} // namespace alpha_shape_3

