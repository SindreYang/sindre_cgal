// CGAL 自适应点集降采样与 WLOP；只使用 NumPy 坐标和原始行号。
#include "compas.h"

#include <CGAL/bilateral_smooth_point_set.h>
#include <CGAL/compute_average_spacing.h>
#include <CGAL/hierarchy_simplify_point_set.h>
#include <CGAL/property_map.h>
#include <CGAL/wlop_simplify_and_regularize_point_set.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace {

using Matrix = compas::RowMatrixXd;
using Rows = Eigen::Ref<const Matrix>;
using compas::Point;
using IndexedPoint = std::pair<Point, int>;
constexpr auto max_rows = (std::numeric_limits<int>::max)();

// 原生近邻距离、协方差均使用 double，拒绝可能导致中间量溢出的坐标。
void validate_points(Rows xyz, Eigen::Index minimum)
{
    if (xyz.cols() != 3 || xyz.rows() < minimum || xyz.rows() > max_rows ||
        !xyz.allFinite() || xyz.cwiseAbs().maxCoeff() > 1e140) {
        throw std::invalid_argument("Expected finite Nx3 points, valid int32 row indices and coordinates within +/-1e140");
    }
}

Point at(Rows xyz, Eigen::Index i)
{
    return Point(xyz(i, 0), xyz(i, 1), xyz(i, 2));
}

// CGAL 选择每簇中的原始点；排序后返回行号而不重采样属性。
Eigen::VectorXi hierarchy_indices(Rows xyz, int cluster_size, double variation)
{
    validate_points(xyz, 1);
    if (cluster_size < 1 || !std::isfinite(variation) || variation <= 0 || variation > 1.0 / 3.0) {
        throw std::invalid_argument("Expected positive cluster_size and maximum_variation in (0, 1/3]");
    }
    std::vector<IndexedPoint> points;
    points.reserve(xyz.rows());
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        points.emplace_back(at(xyz, i), static_cast<int>(i));
    }
    const auto end = CGAL::hierarchy_simplify_point_set(
        points, CGAL::parameters::point_map(CGAL::First_of_pair_property_map<IndexedPoint>())
                    .size(static_cast<unsigned>(cluster_size)).maximum_variation(variation));
    if (end == points.begin()) {
        throw std::runtime_error("CGAL hierarchy simplification returned no representatives");
    }
    Eigen::VectorXi selected(std::distance(points.begin(), end));
    Eigen::Index i = 0;
    for (auto it = points.begin(); it != end; ++it) {
        selected[i++] = it->second;
    }
    std::sort(selected.data(), selected.data() + selected.size());
    return selected;
}

bool safe_radius(double radius)
{
    const double squared = radius * radius;
    return radius > 0 && std::isfinite(squared) && squared >= (std::numeric_limits<double>::min)() * 4;
}

// WLOP 在输入副本上优化新坐标，不把移动后的点冒充原始索引。
Matrix wlop(Rows xyz, double percentage, double radius, int iterations, bool uniform)
{
    validate_points(xyz, 3);
    if (!std::isfinite(percentage) || percentage <= 0 || percentage > 100 ||
        static_cast<double>(xyz.rows()) * (percentage / 100.0) < 1 || iterations < 1 ||
        (radius != 0 && !safe_radius(radius))) {
        throw std::invalid_argument("Invalid WLOP percentage, radius or iteration count");
    }
    std::vector<Point> points;
    points.reserve(xyz.rows());
    {
        std::set<Point> unique;
        for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
            const auto p = at(xyz, i);
            if (!unique.insert(p).second) {
                throw std::invalid_argument("WLOP input must not contain duplicate points");
            }
            points.push_back(p);
        }
    }
    if (radius == 0) {
        // 按 CGAL 默认规则显式估计半径，并在进入 WLOP 前检查数值。
        radius = 8.0 * CGAL::compute_average_spacing<CGAL::Sequential_tag>(points, 6);
        if (!safe_radius(radius)) {
            throw std::runtime_error("Cannot estimate a finite positive WLOP radius at this input scale");
        }
    }
    std::vector<Point> samples;
    const auto count = static_cast<std::size_t>(static_cast<double>(xyz.rows()) * (percentage / 100.0));
    samples.reserve(count);
    CGAL::wlop_simplify_and_regularize_point_set<CGAL::Sequential_tag>(
        points, std::back_inserter(samples),
        CGAL::parameters::select_percentage(percentage).neighbor_radius(radius)
            .number_of_iterations(static_cast<unsigned>(iterations)).require_uniform_sampling(uniform));
    if (samples.size() != count) {
        throw std::runtime_error("CGAL WLOP returned an unexpected sample count");
    }
    Matrix out(samples.size(), 3);
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto& p = samples[i];
        out.row(i) << p.x(), p.y(), p.z();
    }
    if (!out.allFinite()) {
        throw std::runtime_error("CGAL WLOP returned non-finite coordinates");
    }
    return out;
}

// 使用已定向法线进行原生双边投影，点及法线始终与原行号对应。
std::tuple<Matrix, Matrix> bilateral(Rows xyz, Rows normals, int neighbors,
                                     double radius, double angle, int iterations)
{
    validate_points(xyz, 3);
    if (normals.cols() != 3 || normals.rows() != xyz.rows() || !normals.allFinite()) {
        throw std::invalid_argument("Expected finite Nx3 normals matching the input points");
    }
    if (neighbors < 2 || iterations < 1 || !std::isfinite(angle) || angle <= 0 || angle >= 90 ||
        (radius != 0 && !safe_radius(radius))) {
        throw std::invalid_argument("Invalid bilateral neighbor count, radius, angle or iteration count");
    }

    using PointNormal = std::pair<Point, compas::Vector>;
    std::vector<PointNormal> oriented;
    oriented.reserve(xyz.rows());
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        const double scale = normals.row(i).cwiseAbs().maxCoeff();
        if (scale == 0) {
            throw std::invalid_argument("Bilateral smoothing requires nonzero oriented normals");
        }
        // 先缩放后归一化，避免正常法线因坐标幅值导致范数上下溢。
        const Eigen::RowVector3d n = (normals.row(i) / scale).normalized();
        oriented.emplace_back(at(xyz, i), compas::Vector(n.x(), n.y(), n.z()));
    }
    const auto has_extent = [&]() {
        return std::any_of(oriented.cbegin(), oriented.cend(), [&](const PointNormal& e) {
            return CGAL::squared_distance(oriented.front().first, e.first) >
                   (std::numeric_limits<double>::min)() * 16;
        });
    };
    if (!has_extent()) {
        throw std::invalid_argument("Bilateral smoothing needs points with a nonzero spatial extent");
    }

    const auto k = static_cast<unsigned>(std::min<Eigen::Index>(neighbors, xyz.rows() - 1));
    const auto parameters =
        CGAL::parameters::point_map(CGAL::First_of_pair_property_map<PointNormal>())
            .normal_map(CGAL::Second_of_pair_property_map<PointNormal>())
            .neighbor_radius(radius).sharpness_angle(angle);
    for (int step = 0; step < iterations; ++step) {
        if (step > 0 && !has_extent()) {
            throw std::runtime_error("CGAL bilateral smoothing collapsed the point set before the next iteration");
        }
        const double movement = CGAL::bilateral_smooth_point_set<CGAL::Sequential_tag>(oriented, k, parameters);
        if (!std::isfinite(movement) || !std::all_of(oriented.cbegin(), oriented.cend(), [](const PointNormal& e) {
                const auto& [p, n] = e;
                return std::isfinite(p.x()) && std::isfinite(p.y()) && std::isfinite(p.z()) &&
                       std::isfinite(n.squared_length()) && std::abs(n.squared_length() - 1.0) <= 1e-10;
            })) {
            throw std::runtime_error("CGAL bilateral smoothing produced invalid points or normals");
        }
    }
    Matrix points(xyz.rows(), 3), result_normals(xyz.rows(), 3);
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        const auto& [p, n] = oriented[i];
        points.row(i) << p.x(), p.y(), p.z();
        result_normals.row(i) << n.x(), n.y(), n.z();
    }
    return {std::move(points), std::move(result_normals)};
}

} // namespace

NB_MODULE(_pointset_processing, m)
{
    m.def("hierarchy_indices", &hierarchy_indices, "points"_a, "cluster_size"_a, "maximum_variation"_a);
    m.def("wlop", &wlop, "points"_a, "retain_percentage"_a, "neighbor_radius"_a, "iterations"_a,
          "require_uniform_sampling"_a);
    m.def("bilateral", &bilateral, "points"_a, "normals"_a, "neighbors"_a, "neighbor_radius"_a,
          "sharpness_angle"_a, "iterations"_a);
}
