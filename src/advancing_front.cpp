// CGAL 推进前沿：无需点法线，直接返回输入点上的三角面。
#include "compas.h"

#include <CGAL/Advancing_front_surface_reconstruction.h>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>
#include <vector>

namespace {

using Point = compas::Point;

// 检查维度、索引容量和退化输入，明确保留原点顺序。
compas::RowMatrixXi reconstruct(Eigen::Ref<const compas::RowMatrixXd> xyz, double ratio, double beta)
{
    const auto int_limit = (std::numeric_limits<int>::max)();
    if (xyz.cols() != 3 || xyz.rows() < 3 || xyz.rows() > int_limit || !xyz.allFinite()) {
        throw std::invalid_argument("Expected at least three finite Nx3 points with 32-bit row indices");
    }
    if (!std::isfinite(ratio) || ratio <= 0.0) {
        throw std::invalid_argument("radius_ratio_bound must be positive and finite");
    }
    if (!std::isfinite(beta) || beta <= 0.0 || beta >= std::numbers::pi / 2) {
        throw std::invalid_argument("beta must be in (0, pi/2) radians");
    }

    std::vector<Point> points;
    points.reserve(xyz.rows());
    {
        std::set<Point> unique;
        for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
            auto& p = points.emplace_back(xyz(i, 0), xyz(i, 1), xyz(i, 2));
            if (!unique.insert(p).second) {
                throw std::invalid_argument("Duplicate points are not supported");
            }
        }
    }
    bool has_area = false;
    for (std::size_t i = 2; i < points.size(); ++i) {
        if (!CGAL::collinear(points[0], points[1], points[i])) {
            has_area = true;
            break;
        }
    }
    if (!has_area) {
        throw std::invalid_argument("Cannot reconstruct a surface from collinear points");
    }

    std::vector<std::array<std::size_t, 3>> triangles;
    CGAL::advancing_front_surface_reconstruction(
        points.cbegin(), points.cend(), std::back_inserter(triangles), ratio, beta);
    if (triangles.empty() || triangles.size() > static_cast<std::size_t>(int_limit)) {
        throw std::runtime_error("Advancing front produced no triangles or exceeded the index limit");
    }

    compas::RowMatrixXi faces(triangles.size(), 3);
    for (std::size_t i = 0; i < triangles.size(); ++i) {
        const auto [a, b, c] = triangles[i];
        if (a >= points.size() || b >= points.size() || c >= points.size() ||
            CGAL::collinear(points[a], points[b], points[c])) {
            throw std::runtime_error("Advancing front produced an invalid triangle");
        }
        faces.row(i) << static_cast<int>(a), static_cast<int>(b), static_cast<int>(c);
    }
    return faces;
}

} // namespace

NB_MODULE(_advancing_front, m)
{
    using namespace nanobind::literals;
    m.def("reconstruct", &reconstruct, "points"_a, "radius_ratio_bound"_a, "beta"_a);
}
