// 可复用的三维点集索引，保留重复点及原始行号。
#include "compas.h"
#include <CGAL/Fuzzy_iso_box.h>
#include <CGAL/Orthogonal_incremental_neighbor_search.h>
#include <CGAL/Search_traits_3.h>
#include <CGAL/Search_traits_adapter.h>
#include <CGAL/property_map.h>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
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

    static Hit hit(const Search::iterator& it)
    {
        const auto value = *it;
        const double distance = CGAL::to_double(value.second);
        if (!std::isfinite(distance)) throw std::overflow_error("Squared distance is not finite");
        return {distance, value.first.second};
    }

public:
    explicit PointKDTree(Rows points) : count_(points.rows())
    {
        validate(points);
        for (Eigen::Index i = 0; i < count_; ++i) tree_.insert(Entry(point(points, i), static_cast<int>(i)));
        if (count_) tree_.build();
    }

    std::tuple<compas::RowMatrixXi, compas::RowMatrixXd>
    get_neighbors(Rows queries, int requested, bool farthest) const
    {
        validate(queries);
        if (requested < 0) throw std::invalid_argument("k must be non-negative");
        const auto k = std::min<Eigen::Index>(requested, count_);
        compas::RowMatrixXi indices(queries.rows(), k);
        compas::RowMatrixXd distances(queries.rows(), k);
        if (!k) return {std::move(indices), std::move(distances)};
        for (Eigen::Index row = 0; row < queries.rows(); ++row) {
            Search search(tree_, point(queries, row), 0.0, !farthest);
            std::vector<Hit> hits;
            for (auto it = search.begin(); it != search.end(); ++it) {
                const auto current = hit(it);
                if (hits.size() >= static_cast<std::size_t>(k) && current.first != hits.back().first) break;
                hits.push_back(current);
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

    compas::RowMatrixXi get_radius(Rows center, double radius) const
    {
        validate(center);
        const double square = radius * radius;
        if (center.rows() != 1 || radius < 0 || !std::isfinite(square)) {
            throw std::invalid_argument("Expected one center and a non-negative radius with finite square");
        }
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

    compas::RowMatrixXi get_box(Rows bounds) const
    {
        validate(bounds);
        if (bounds.rows() != 2 || (bounds.row(0).array() > bounds.row(1).array()).any()) {
            throw std::invalid_argument("Expected ordered lower and upper bounds");
        }
        std::vector<int> result;
        if (count_) {
            CGAL::Fuzzy_iso_box<Traits> box(point(bounds, 0), point(bounds, 1));
            std::vector<Entry> found;
            tree_.search(std::back_inserter(found), box);
            for (const auto& item : found) result.push_back(item.second);
        }
        std::sort(result.begin(), result.end());
        return index_column(result);
    }
};
} // namespace

NB_MODULE(_point_search, m)
{
    nb::class_<PointKDTree>(m, "PointKDTree")
        .def(nb::init<Rows>(), "points"_a)
        .def("neighbors", &PointKDTree::get_neighbors, "queries"_a, "k"_a, "farthest"_a)
        .def("radius", &PointKDTree::get_radius, "center"_a, "radius"_a)
        .def("box", &PointKDTree::get_box, "bounds"_a);
}
