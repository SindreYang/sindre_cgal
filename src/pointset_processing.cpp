// CGAL 自适应点集降采样与 WLOP；只使用 NumPy 坐标和原始行号。
#include "compas.h"

#include <CGAL/bilateral_smooth_point_set.h>
#include <CGAL/compute_average_spacing.h>
#include <CGAL/edge_aware_upsample_point_set.h>
#include <CGAL/hierarchy_simplify_point_set.h>
#include <CGAL/poisson_eliminate.h>
#include <CGAL/property_map.h>
#include <CGAL/wlop_simplify_and_regularize_point_set.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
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

// 返回原始行号；渐进模式保留原生前缀顺序。
Eigen::VectorXi poisson_indices(Rows xyz, int target, int dimension, double radius, bool progressive)
{
    validate_points(xyz, 2);
    if (target < 1 || target >= xyz.rows()) {
        throw std::invalid_argument("target_count must be positive and smaller than the input count");
    }
    if (dimension != 2 && dimension != 3) {
        throw std::invalid_argument("dimension must be 2 (surface) or 3 (volume)");
    }
    if (radius == 0.0) {
        const Eigen::RowVector3d extents = xyz.colwise().maxCoeff() - xyz.colwise().minCoeff();
        double box_volume = 1.0;
        for (auto extent : extents) {
            box_volume *= extent;
        }
        if (!std::isfinite(box_volume) || box_volume < (std::numeric_limits<double>::min)()) {
            throw std::invalid_argument("Default radius needs a finite nonzero box volume; specify maximum_radius");
        }
        const double sample_volume = box_volume / static_cast<double>(target);
        radius = dimension == 2 ? 2.0 * std::sqrt(sample_volume / (2.0 * std::sqrt(3.0)))
            : 2.0 * std::pow(sample_volume / (4.0 * std::sqrt(2.0)), 1.0 / 3.0);
    }
    double last_radius = radius;
    for (int count = target; progressive && count >= 3; count >>= 1) {
        last_radius *= std::pow(2.0, 1.0 / 3.0);
    }
    if (!safe_radius(radius) || !safe_radius(last_radius)) {
        throw std::invalid_argument("maximum_radius is outside the representable squared-distance range");
    }

    // 6.2.1 的输出是点而非输入记录；坐标互异后可无歧义恢复行号。
    std::vector<Point> points, selected;
    points.reserve(xyz.rows());
    selected.reserve(target);
    std::map<Point, int> original_rows;
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        const auto point = at(xyz, i);
        if (!original_rows.emplace(point, static_cast<int>(i)).second) {
            throw std::invalid_argument("Poisson elimination requires distinct input points");
        }
        points.push_back(point);
    }
    CGAL::poisson_eliminate(points, static_cast<std::size_t>(target), std::back_inserter(selected),
        CGAL::parameters::dimension(static_cast<unsigned>(dimension))
            .maximum_radius(radius).progressive(progressive));
    if (selected.size() != static_cast<std::size_t>(target)) {
        throw std::runtime_error("CGAL Poisson elimination did not return the requested count");
    }
    Eigen::VectorXi result(target);
    for (int i = 0; i < target; ++i) {
        const auto row = original_rows.find(selected[i]);
        if (row == original_rows.end()) {
            throw std::runtime_error("CGAL Poisson elimination returned a point outside the input");
        }
        result[i] = row->second;
        original_rows.erase(row);
    }
    if (!progressive) {
        std::sort(result.data(), result.data() + result.size());
    }
    return result;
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

using PointNormal = std::pair<Point, compas::Vector>;

// 统一转换上采样和双边平滑的输入法线，不改写原始数组。
std::vector<PointNormal> get_oriented_points(Rows xyz, Rows normals)
{
    if (normals.cols() != 3 || normals.rows() != xyz.rows() || !normals.allFinite()) {
        throw std::invalid_argument("Expected finite Nx3 normals matching the input points");
    }
    std::vector<PointNormal> oriented;
    oriented.reserve(xyz.rows());
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        const double scale = normals.row(i).cwiseAbs().maxCoeff();
        if (scale == 0) {
            throw std::invalid_argument("Expected nonzero oriented normals");
        }
        // 先缩放后归一化，避免正常法线因坐标幅值导致范数上下溢。
        const Eigen::RowVector3d n = (normals.row(i) / scale).normalized();
        oriented.emplace_back(at(xyz, i), compas::Vector(n.x(), n.y(), n.z()));
    }
    return oriented;
}

// 使用已定向法线进行原生双边投影，点及法线始终与原行号对应。
std::tuple<Matrix, Matrix> bilateral(Rows xyz, Rows normals, int neighbors,
                                     double radius, double angle, int iterations)
{
    validate_points(xyz, 3);
    if (neighbors < 2 || iterations < 1 || !std::isfinite(angle) || angle <= 0 || angle >= 90 ||
        (radius != 0 && !safe_radius(radius))) {
        throw std::invalid_argument("Invalid bilateral neighbor count, radius, angle or iteration count");
    }

    auto oriented = get_oriented_points(xyz, normals);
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

// 新点附加到输入之后；原坐标不动，全部法线使用单位向量。
std::tuple<Matrix, Matrix> edge_upsample(Rows xyz, Rows normals, int target, double radius,
                                         double angle, double edge_sensitivity)
{
    validate_points(xyz, 3);
    if (target < xyz.rows() || !std::isfinite(angle) || angle < 0 || angle > 90 ||
        !std::isfinite(edge_sensitivity) || edge_sensitivity < 0 || edge_sensitivity > 1 ||
        (radius != 0 && !safe_radius(radius))) {
        throw std::invalid_argument("Invalid upsampling target, radius, angle or edge sensitivity");
    }
    auto oriented = get_oriented_points(xyz, normals);
    std::set<Point> unique;
    for (const auto& e : oriented) {
        if (!unique.insert(e.first).second) {
            throw std::invalid_argument("Edge-aware upsampling needs unique input coordinates");
        }
    }
    std::vector<PointNormal> added;
    if (target > xyz.rows()) {
        const auto point_map = CGAL::First_of_pair_property_map<PointNormal>();
        // 沿用原生六近邻尺度，并在进入内部规则网格前检查其容量。
        const double spacing = CGAL::compute_average_spacing<CGAL::Sequential_tag>(
            oriented, 6, CGAL::parameters::point_map(point_map));
        double initial_radius = radius == 0 || radius < spacing ? spacing * 3.0 : radius;
        if (!safe_radius(initial_radius * 0.004)) {
            throw std::invalid_argument("Upsampling radius or coordinate extent is numerically degenerate");
        }
        const Eigen::RowVector3d span = xyz.colwise().maxCoeff() - xyz.colwise().minCoeff();
        const auto fits_grid = [&](double trial_radius) {
            // CGAL 6.2.1 最多 20 轮，每轮半径最多缩小到前一轮的 0.75。
            const double min_radius = trial_radius * 0.004;
            double cells = 1;
            for (Eigen::Index axis = 0; axis < 3; ++axis) {
                cells *= (std::max)(1.0, std::ceil(span[axis] / min_radius));
            }
            return std::isfinite(cells) && cells <= 64000000.0;
        };
        if (!fits_grid(initial_radius)) {
            if (radius != 0) {
                throw std::invalid_argument("Upsampling grid would be too large; increase neighbor_radius or partition the cloud");
            }
            // 自动模式增大初始半径以减小内部网格，明确指定半径时不静默调大。
            do {
                initial_radius *= 2;
            } while (!fits_grid(initial_radius));
        }
        CGAL::edge_aware_upsample_point_set<CGAL::Sequential_tag>(
            oriented, std::back_inserter(added),
            CGAL::parameters::point_map(point_map)
                .normal_map(CGAL::Second_of_pair_property_map<PointNormal>())
                .number_of_output_points(static_cast<std::size_t>(target)).neighbor_radius(initial_radius)
                .sharpness_angle(angle).edge_sensitivity(edge_sensitivity));
        if (added.size() != static_cast<std::size_t>(target - xyz.rows())) {
            throw std::runtime_error("CGAL edge-aware upsampling did not reach the requested target");
        }
    }

    Matrix out(target, 3), out_normals(target, 3);
    out.topRows(xyz.rows()) = xyz;
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        const auto& n = oriented[i].second;
        out_normals.row(i) << n.x(), n.y(), n.z();
    }
    for (std::size_t i = 0; i < added.size(); ++i) {
        const auto& [p, n] = added[i];
        const double squared_norm = n.squared_length();
        if (!std::isfinite(p.x()) || !std::isfinite(p.y()) || !std::isfinite(p.z()) ||
            !std::isfinite(squared_norm) || squared_norm <= 0 || !unique.insert(p).second) {
            throw std::runtime_error("CGAL edge-aware upsampling returned invalid or coincident points or normals");
        }
        const auto j = xyz.rows() + static_cast<Eigen::Index>(i);
        const double length = std::sqrt(squared_norm);
        out.row(j) << p.x(), p.y(), p.z();
        out_normals.row(j) << n.x() / length, n.y() / length, n.z() / length;
    }
    return {std::move(out), std::move(out_normals)};
}

} // namespace

NB_MODULE(_pointset_processing, m)
{
    m.def("hierarchy_indices", &hierarchy_indices, "points"_a, "cluster_size"_a, "maximum_variation"_a);
    m.def("poisson_indices", &poisson_indices, "points"_a, "target_count"_a, "dimension"_a,
          "maximum_radius"_a, "progressive"_a);
    m.def("wlop", &wlop, "points"_a, "retain_percentage"_a, "neighbor_radius"_a, "iterations"_a,
          "require_uniform_sampling"_a);
    m.def("bilateral", &bilateral, "points"_a, "normals"_a, "neighbors"_a, "neighbor_radius"_a,
          "sharpness_angle"_a, "iterations"_a);
    m.def("edge_upsample", &edge_upsample, "points"_a, "normals"_a, "target_count"_a, "neighbor_radius"_a,
          "sharpness_angle"_a, "edge_sensitivity"_a);
}
