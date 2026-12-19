// 可复用的三维点集索引，保留重复点及原始行号。
#include "compas.h"
#include <CGAL/Fuzzy_iso_box.h>
#include <CGAL/Fuzzy_sphere.h>
#include <CGAL/Orthogonal_k_neighbor_search.h>
#include <CGAL/Orthogonal_incremental_neighbor_search.h>
#include <CGAL/Search_traits_3.h>
#include <CGAL/Search_traits_adapter.h>
#include <CGAL/property_map.h>
#include <nanobind/make_iterator.h>
#include <nanobind/stl/optional.h>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>

namespace {
using Point = compas::Point;
using Entry = std::pair<Point, int>;
using Traits = CGAL::Search_traits_adapter<Entry, CGAL::First_of_pair_property_map<Entry>,
                                          CGAL::Search_traits_3<compas::Kernel>>;
using Search = CGAL::Orthogonal_incremental_neighbor_search<Traits>;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using Hit = std::pair<double, int>;

compas::RowMatrixXi index_column(const std::vector<int>& indices)
{
    compas::RowMatrixXi result(indices.size(), 1);
    for (std::size_t i = 0; i < indices.size(); ++i) result(i, 0) = indices[i];
    return result;
}

class PointKDTree {
    Search::Tree tree_;
    Eigen::Index count_;

    static void validate(Rows rows)
    {
        if (rows.cols() != 3 || !rows.allFinite() || rows.rows() > (std::numeric_limits<int>::max)()) {
            throw std::invalid_argument("Expected finite Nx3 points with 32-bit indices");
        }
    }

    static Point point(Rows rows, Eigen::Index i)
    {
        return Point(rows(i,0), rows(i,1), rows(i,2));
    }

    template<class Iterator>
    static Hit hit(const Iterator& it)
    {
        const auto value = *it;
        const double distance = CGAL::to_double(value.second);
        if (!std::isfinite(distance)) throw std::overflow_error("Squared distance is not finite");
        return {distance, value.first.second};
    }

    // 仅在调用方请求下一项时推进 CGAL 游标，不预先枚举或排序所有邻居。
    struct NeighborRows {
        Search::iterator it;

        bool operator==(const NeighborRows& other) const { return it == other.it; }
        NeighborRows& operator++() { ++it; return *this; }
        std::tuple<int, double> operator*() const {
            const auto [distance, index] = hit(it);
            return {index, distance};
        }
    };

    // 模糊范围使用坐标单位；近似 k 邻居的 epsilon 则是无量纲相对误差。
    static void check_epsilon(double epsilon)
    {
        if (epsilon < 0. || !std::isfinite(epsilon))
            throw std::invalid_argument("epsilon must be finite and non-negative");
    }

    static CGAL::Fuzzy_sphere<Traits> sphere(Rows center, double radius, double epsilon)
    {
        validate(center);
        check_epsilon(epsilon);
        const double outer = radius + epsilon;
        if (center.rows() != 1 || radius < 0. || !std::isfinite(outer * outer))
            throw std::invalid_argument("Expected one center and a non-negative radius with finite outer square");
        return CGAL::Fuzzy_sphere<Traits>(point(center, 0), radius, epsilon);
    }

    static CGAL::Fuzzy_iso_box<Traits> box(Rows bounds, double epsilon)
    {
        validate(bounds);
        check_epsilon(epsilon);
        if (bounds.rows() != 2 || (bounds.row(0).array() > bounds.row(1).array()).any())
            throw std::invalid_argument("Expected ordered lower and upper bounds");
        if (!(bounds.row(0).array() - epsilon).isFinite().all() ||
            !(bounds.row(1).array() + epsilon).isFinite().all())
            throw std::invalid_argument("epsilon produces non-finite outer bounds");
        // Fuzzy_iso_box 内含角点的坐标迭代器；直接构造返回值，避免额外复制。
        return CGAL::Fuzzy_iso_box<Traits>(point(bounds, 0), point(bounds, 1), epsilon);
    }

    // 非缓存的 KD 树使用 contains，闭球边界和半径为零的重复点都算命中。
    template<class Range>
    std::optional<int> any(const Range& range) const
    {
        if (count_) {
            const auto found = tree_.search_any_point(range);
            if (found) return found->second;
        }
        return std::nullopt;
    }

    template<class Range>
    compas::RowMatrixXi all(const Range& range) const
    {
        std::vector<int> result;
        if (count_) {
            std::vector<Entry> found;
            tree_.search(std::back_inserter(found), range);
            result.reserve(found.size());
            for (const auto& item : found) result.push_back(item.second);
        }
        std::sort(result.begin(), result.end());
        return index_column(result);
    }

public:
    explicit PointKDTree(Rows points) : count_(points.rows())
    {
        validate(points);
        for (Eigen::Index i = 0; i < count_; ++i) tree_.insert(Entry(point(points, i), static_cast<int>(i)));
        if (count_) tree_.build();
    }

    // 游标只依赖不可变的树和已复制的查询点，绑定层让游标持有树的生命周期。
    auto browse(Rows query, bool farthest) const
    {
        validate(query);
        if (query.rows() != 1) throw std::invalid_argument("Expected one query point");
        Search search(tree_, point(query, 0), 0., !farthest);
        return nb::make_iterator(nb::type<PointKDTree>(), "_NeighborRows",
                                 NeighborRows{search.begin()}, NeighborRows{search.end()});
    }

    std::tuple<compas::RowMatrixXi, compas::RowMatrixXd>
    get_neighbors(Rows queries, int requested, bool farthest, double epsilon) const
    {
        validate(queries);
        check_epsilon(epsilon);
        if (!std::isfinite((1. + epsilon) * (1. + epsilon)))
            throw std::invalid_argument("epsilon gives a non-finite squared distance factor");
        if (requested < 0) throw std::invalid_argument("k must be non-negative");
        const auto k = std::min<Eigen::Index>(requested, count_);
        compas::RowMatrixXi indices(queries.rows(), k);
        compas::RowMatrixXd distances(queries.rows(), k);
        if (!k) return {std::move(indices), std::move(distances)};
        for (Eigen::Index row = 0; row < queries.rows(); ++row) {
            std::vector<Hit> hits;
            hits.reserve(k);
            if (epsilon > 0.) {
                CGAL::Orthogonal_k_neighbor_search<Traits> search(
                    tree_, point(queries, row), static_cast<unsigned int>(k), epsilon, !farthest);
                for (auto it = search.begin(); it != search.end(); ++it) hits.push_back(hit(it));
            } else {
                // 原精确路径必须读完整个临界等距组，再按原行号打破并列。
                Search search(tree_, point(queries, row), 0.0, !farthest);
                for (auto it = search.begin(); it != search.end(); ++it) {
                    const auto current = hit(it);
                    if (hits.size() >= static_cast<std::size_t>(k) && current.first != hits.back().first) break;
                    hits.push_back(current);
                }
            }
            const auto less = [&](const Hit& a, const Hit& b) {
                if (a.first == b.first) return a.second < b.second;
                return farthest ? a.first > b.first : a.first < b.first;
            };
            if (hits.size() < static_cast<std::size_t>(k)) {
                throw std::runtime_error("CGAL point search produced too few neighbors");
            }
            std::partial_sort(hits.begin(), hits.begin() + k, hits.end(), less);
            for (Eigen::Index i = 0; i < k; ++i) {
                distances(row, i) = hits[i].first;
                indices(row, i) = hits[i].second;
            }
        }
        return {std::move(indices), std::move(distances)};
    }

    compas::RowMatrixXi get_radius(Rows center, double radius, double epsilon) const
    {
        const auto range = sphere(center, radius, epsilon);
        if (epsilon > 0.) return all(range);
        // 沿用精确闭球的原增量路径，包括平方距离溢出检查。
        const double square = radius * radius;
        std::vector<int> result;
        if (count_) {
            Search search(tree_, point(center, 0));
            for (auto it = search.begin(); it != search.end(); ++it) {
                const auto [distance, index] = hit(it);
                if (distance > square) break;
                result.push_back(index);
            }
        }
        std::sort(result.begin(), result.end());
        return index_column(result);
    }

    compas::RowMatrixXi get_box(Rows bounds, double epsilon) const
    {
        return all(box(bounds, epsilon));
    }

    std::optional<int> any_radius(Rows center, double radius, double epsilon) const
    {
        return any(sphere(center, radius, epsilon));
    }

    std::optional<int> any_box(Rows bounds, double epsilon) const
    {
        return any(box(bounds, epsilon));
    }
};
} // namespace

NB_MODULE(_point_search, m)
{
    nb::class_<PointKDTree>(m, "PointKDTree")
        .def(nb::init<Rows>(), "points"_a)
        .def("neighbors", &PointKDTree::get_neighbors, "queries"_a, "k"_a, "farthest"_a, "epsilon"_a = 0.)
        .def("browse", &PointKDTree::browse, "point"_a, "farthest"_a, nb::keep_alive<0, 1>())
        .def("radius", &PointKDTree::get_radius, "center"_a, "radius"_a, "epsilon"_a = 0.)
        .def("box", &PointKDTree::get_box, "bounds"_a, "epsilon"_a = 0.)
        .def("any_radius", &PointKDTree::any_radius, "center"_a, "radius"_a, "epsilon"_a = 0.)
        .def("any_box", &PointKDTree::any_box, "bounds"_a, "epsilon"_a = 0.);
}
