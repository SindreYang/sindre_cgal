// CGAL 固定 Alpha 形状及其局部原生更新，不重算整个 Alpha 谱。
#pragma once
#include "tri3_common.h"

#include <CGAL/Fixed_alpha_shape_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>

namespace fixed_alpha_3 {
using namespace tri3;
using Key = std::pair<Point, K::FT>;
using Result = std::tuple<Matrix, Matrix, Matrix, Matrix, Indices>;

struct KeyLess {
    bool operator()(const Key& a, const Key& b) const
    {
        const K::Less_xyz_3 less;
        return less(a.first, b.first) || (!less(b.first, a.first) && a.second < b.second);
    }
};

template<class Dt>
class FixedQuery
{
    using Shape = CGAL::Fixed_alpha_shape_3<Dt>;
    using Vertex = typename Shape::Vertex_handle;
    using Site = typename Shape::Point;
    static constexpr bool weighted = Dt::Weighted_tag::value;
    std::unique_ptr<Shape> shape_;
    std::map<Key, int, KeyLess> ids_;
    std::map<int, Vertex> visible_;
    int next_id_ = 0;

    static Key key(const Site& site)
    {
        if constexpr (weighted) return {site.point(), site.weight()};
        else return {site, K::FT(0)};
    }

    static Site site(const Row& row, const double weight)
    {
        const Point p = point(row);
        if (!std::isfinite(weight) || (!weighted && weight != 0))
            throw std::invalid_argument("Expected a finite weight (0 in unweighted mode)");
        if constexpr (weighted) return Site(p, K::FT(weight));
        else return p;
    }

    void assign_visible_ids()
    {
        visible_.clear();
        for (const auto& v : shape_->finite_vertex_handles()) {
            const auto it = ids_.find(key(v->point()));
            if (it == ids_.end()) throw std::runtime_error("Unexpected native fixed-alpha visible site");
            v->info() = it->second;
            if (!visible_.emplace(v->info(), v).second)
                throw std::runtime_error("Duplicate native fixed-alpha visible site");
        }
    }

    bool remains_full_dimensional(Vertex removed) const
    {
        std::array<Point, 3> frame{};
        int rank = 0;
        for (const auto& v : shape_->finite_vertex_handles()) {
            if (v == removed) continue;
            const Point p = key(v->point()).first;
            if (rank == 0 || (rank == 1 && p != frame[0]) ||
                (rank == 2 && !CGAL::collinear(frame[0], frame[1], p))) {
                frame[rank++] = p;
            } else if (rank == 3 && !CGAL::coplanar(frame[0], frame[1], frame[2], p)) {
                return true;
            }
        }
        return false;
    }

public:
    FixedQuery(const Rows& rows, double alpha, const Eigen::VectorXd& weights)
    {
        check_rows(rows);
        if (!std::isfinite(alpha) || (!weighted && alpha < 0))
            throw std::invalid_argument("Expected a finite alpha (nonnegative in unweighted mode)");
        if ((weighted && weights.size() != rows.rows()) || (!weighted && weights.size()) || !weights.allFinite())
            throw std::invalid_argument("Expected one finite weight per point in weighted mode");
        Dt dt;
        for (Eigen::Index i = 0; i < rows.rows(); ++i) {
            const auto p = site(rows.row(i), weighted ? weights(i) : 0);
            if (!ids_.emplace(key(p), static_cast<int>(i)).second)
                throw std::invalid_argument("Duplicate fixed-alpha input sites");
            dt.insert(p);
        }
        if (dt.dimension() != 3) throw std::invalid_argument("Visible sites must span three dimensions");
        next_id_ = static_cast<int>(rows.rows());
        shape_ = std::make_unique<Shape>(dt, K::FT(alpha));
        assign_visible_ids();
    }

    int insert(const Row& row, double weight)
    {
        const Site p = site(row, weight);
        const auto k = key(p);
        const auto found = ids_.find(k);
        if (found != ids_.end()) return found->second;
        const int idx = checked_id(next_id_);
        shape_->insert(p);
        ids_.emplace(k, idx);
        ++next_id_;
        assign_visible_ids();
        return idx;
    }

    void remove(int idx)
    {
        const auto v = vertex_for<Shape>(visible_, idx);
        if constexpr (weighted) {
            // 上游降维分支在回插被移除胞元内的隐藏点之前返回；不允许静默丢数据。
            if (!remains_full_dimensional(v))
                throw std::invalid_argument("Weighted fixed-alpha removal must preserve dimension 3");
        }
        const auto old = key(v->point());
        shape_->remove(v);
        ids_.erase(old);
        assign_visible_ids();
    }

    Indices get_hidden_vertices() const
    {
        Indices out(ids_.size() - visible_.size());
        Eigen::Index i = 0;
        for (const auto& [k, index] : ids_)
            if (!visible_.contains(index)) out(i++) = index;
        if (i > 1) std::sort(out.data(), out.data() + i);
        return out;
    }

    Result get_shape(bool regularized) const
    {
        const auto& s = *shape_;
        std::vector<std::array<int, 4>> cells;
        std::vector<std::array<int, 3>> boundary, singular_faces;
        std::vector<std::array<int, 2>> singular_edges;
        std::vector<int> singular_points;
        if (s.dimension() == 3) {
            for (const auto& c : s.finite_cell_handles())
                if (s.classify(c) == Shape::INTERIOR) cells.push_back(cell_ids(s, c));
            for (auto fit = s.finite_facets_begin(); fit != s.finite_facets_end(); ++fit) {
                const auto status = s.classify(*fit);
                if (status == Shape::REGULAR) {
                    auto f = *fit;
                    if (s.classify(f.first) != Shape::INTERIOR) f = s.mirror_facet(f);
                    if (s.classify(f.first) != Shape::INTERIOR)
                        throw std::runtime_error("Fixed-alpha boundary with no adjacent solid cell");
                    const auto c = f.first;
                    const int j = f.second;
                    const auto a = c->vertex((j + 1) % 4), b = c->vertex((j + 2) % 4), d = c->vertex((j + 3) % 4);
                    std::array<int, 3> ids{a->info(), b->info(), d->info()};
                    if (CGAL::orientation(key(a->point()).first, key(b->point()).first,
                                          key(d->point()).first, key(c->vertex(j)->point()).first) == CGAL::POSITIVE) {
                        std::swap(ids[1], ids[2]);
                    }
                    boundary.push_back(ids);
                } else if (!regularized && status == Shape::SINGULAR) {
                    auto ids = facet_ids(s, *fit);
                    std::sort(ids.begin(), ids.end());
                    singular_faces.push_back(ids);
                }
            }
            if (!regularized) {
                for (auto eit = s.finite_edges_begin(); eit != s.finite_edges_end(); ++eit) {
                    if (s.classify(*eit) != Shape::SINGULAR) continue;
                    const int x = eit->first->vertex(eit->second)->info(), y = eit->first->vertex(eit->third)->info();
                    singular_edges.push_back({(std::min)(x, y), (std::max)(x, y)});
                }
                for (const auto& v : s.finite_vertex_handles())
                    if (s.classify(v) == Shape::SINGULAR) singular_points.push_back(v->info());
            }
        }
        std::sort(singular_faces.begin(), singular_faces.end());
        std::sort(singular_edges.begin(), singular_edges.end());
        std::sort(singular_points.begin(), singular_points.end());
        Indices points(singular_points.size());
        for (std::size_t i = 0; i < singular_points.size(); ++i) points(i) = singular_points[i];
        return {matrix(cells), matrix(boundary), matrix(singular_faces), matrix(singular_edges), std::move(points)};
    }
};

template<class Native, class Python>
void register_queries(Python& py)
{
    py.def("insert", [](Native& s, const Row& p, double w) { return s.insert(p, w); }, "point"_a, "weight"_a)
        .def("remove", [](Native& s, int idx) { s.remove(idx); }, "vertex_id"_a)
        .def("get_hidden_vertices", [](const Native& s) { return s.get_hidden_vertices(); })
        .def("get_shape", [](const Native& s, bool r) { return s.get_shape(r); }, "regularized"_a);
}
} // namespace fixed_alpha_3
