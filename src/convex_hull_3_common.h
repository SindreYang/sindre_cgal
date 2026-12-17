// 三维凸包共用精确坐标转换、有序原始行号和原生维数预检。
#pragma once

#include "compas.h"

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <algorithm>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

namespace spatial_hull {
using K = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = K::Point_3;
using Points = std::vector<Point>;
using Mesh = CGAL::Surface_mesh<Point>;
using Rows = compas::RowMatrixXd;
using Triangles = compas::RowMatrixXi;

inline Points read_points(const Rows& rows)
{
    if (rows.cols() != 3 || rows.rows() > (std::numeric_limits<int>::max)() || !rows.allFinite()) {
        throw std::invalid_argument("Expected finite Nx3 coordinates with int32 row indices");
    }
    Points points;
    points.reserve(rows.rows());
    for (Eigen::Index i = 0; i < rows.rows(); ++i) points.emplace_back(rows(i, 0), rows(i, 1), rows(i, 2));
    return points;
}

struct Sites {
    std::map<Point, int, K::Less_xyz_3> source;
    Points points;

    explicit Sites(const Rows& rows)
    {
        const auto input = read_points(rows);
        for (std::size_t i = 0; i < input.size(); ++i) source.try_emplace(input[i], static_cast<int>(i));
        points.reserve(source.size());
        // 6.2.1 共线时以相对首点距离取端点；使首点必为字典序极点。
        for (const auto& [point, i] : source) points.push_back(point);
    }

    Eigen::VectorXi source_indices(const Points& selected) const
    {
        Eigen::VectorXi result(selected.size());
        for (std::size_t i = 0; i < selected.size(); ++i) result(i) = source.at(selected[i]);
        return result;
    }
};

inline int rank(const Points& points)
{
    if (points.empty()) return -1;
    if (points.size() == 1) return 0;
    const Point &p = points[0], &q = points[1];
    auto r = std::find_if(points.begin() + 2, points.end(), [&](const Point& x) {
        return !CGAL::collinear(p, q, x);
    });
    if (r == points.end()) return 1;
    return std::any_of(r + 1, points.end(), [&](const Point& x) {
        return !CGAL::coplanar(p, q, *r, x);
    }) ? 3 : 2;
}

inline std::vector<K::Direction_3> read_directions(const Rows& rows)
{
    const auto points = read_points(rows);
    std::vector<K::Direction_3> result;
    result.reserve(points.size());
    for (const Point& p : points) {
        if (p == CGAL::ORIGIN) throw std::invalid_argument("Support direction must be nonzero");
        result.push_back((p - CGAL::ORIGIN).direction());
    }
    return result;
}

Mesh checked_convex_surface(const Rows& points, const Triangles& faces);
void bind_surface(nb::module_& m);
void bind_queries(nb::module_& m);
} // namespace spatial_hull
