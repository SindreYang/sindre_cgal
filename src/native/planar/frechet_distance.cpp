// 连续 Fréchet 距离：按原顺序比较线段轨迹，非离散近邻距离。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Frechet_distance.h>
#include <nanobind/stl/pair.h>
#include <cmath>
#include <limits>
#include <type_traits>

namespace {
using Matrix = compas::RowMatrixXd;
using K = CGAL::Exact_predicates_exact_constructions_kernel;

template<int dimension>
auto curve(const Matrix& rows)
{
    using Point = std::conditional_t<dimension == 2, K::Point_2, K::Point_3>;
    std::vector<Point> result;
    result.reserve(rows.rows());
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        Point point = [&]() {
            if constexpr (dimension == 2) return Point(rows(i,0), rows(i,1));
            else return Point(rows(i,0), rows(i,1), rows(i,2));
        }();
        // 连续重复点只表示停留，不改变任一路径的连续距离。
        if (result.empty() || result.back() != point) result.push_back(point);
    }
    return result;
}

double check(const Matrix& a, const Matrix& b, double parameter)
{
    if ((a.cols() != 2 && a.cols() != 3) || a.cols() != b.cols() ||
        !a.rows() || !b.rows() || !a.allFinite() || !b.allFinite())
        throw std::invalid_argument("Expected nonempty finite Nx2 or Nx3 polylines of the same dimension");
    if (!std::isfinite(parameter) || parameter < 0)
        throw std::invalid_argument("Expected a finite nonnegative distance parameter");
    if (std::max(a.cwiseAbs().maxCoeff(), b.cwiseAbs().maxCoeff()) > 1e140)
        throw std::invalid_argument("Rescale coordinates before Frechet computation");
    double diameter_bound = 0;
    for (Eigen::Index i = 0; i < a.cols(); ++i) {
        const double lo = std::min(a.col(i).minCoeff(), b.col(i).minCoeff());
        const double hi = std::max(a.col(i).maxCoeff(), b.col(i).maxCoeff());
        if (hi != lo) {
            // 上界必须向上舍入；不能用向下舍入的差值跳过阈值判定。
            const double inf = std::numeric_limits<double>::infinity();
            diameter_bound = std::nextafter(diameter_bound + std::nextafter(hi - lo, inf), inf);
        }
    }
    return diameter_bound;
}

template<int dimension>
bool exceeds_checked(const Matrix& a, const Matrix& b, double threshold)
{
    const auto left = curve<dimension>(a), right = curve<dimension>(b);
    const auto squared_threshold = CGAL::square(K::FT(threshold));
    const auto far = [&](const auto& p, const auto& q) {
        return CGAL::squared_distance(p,q) > squared_threshold;
    };
    if (far(left.front(), right.front()) || far(left.back(), right.back())) return true;
    // 单点对折线的最大距离必出现在顶点；用精确平方比较处理阈值边界。
    if (left.size() == 1) {
        for (const auto& p : right) if (far(left.front(), p)) return true;
        return false;
    }
    if (right.size() == 1) {
        for (const auto& p : left) if (far(right.front(), p)) return true;
        return false;
    }
    return CGAL::is_Frechet_distance_larger(left, right, threshold);
}

bool exceeds(const Matrix& a, const Matrix& b, double threshold)
{
    if (threshold >= check(a,b,threshold)) return false;
    return a.cols() == 2 ? exceeds_checked<2>(a,b,threshold) : exceeds_checked<3>(a,b,threshold);
}

std::pair<double,double> interval(const Matrix& a, const Matrix& b, double error)
{
    const double span = check(a,b,error);
    if (error <= 0) throw std::invalid_argument("Expected a strictly positive error bound");
    if (span == 0) return {0,0};
    // CGAL 的误差二分使用 double 中点；不能请求小于数值分辨率的宽度。
    if (error < 64 * std::numeric_limits<double>::epsilon() * span || span < 1e-140)
        throw std::invalid_argument("Rescale coordinates or increase the error bound");
    if (error > span) return {0,span};
    auto result = a.cols() == 2
        ? CGAL::bounded_error_Frechet_distance(curve<2>(a), curve<2>(b), error / 2)
        : CGAL::bounded_error_Frechet_distance(curve<3>(a), curve<3>(b), error / 2);
    // 给内部双精度包围盒对角线及边界二分留出舍入余量。
    const double rounding = 8 * std::numeric_limits<double>::epsilon() * span;
    result.first = std::max(0.0, result.first - rounding);
    result.second += rounding;
    if (!std::isfinite(result.first) || !std::isfinite(result.second) ||
        result.first < 0 || result.second < result.first || result.second - result.first > error)
        throw std::runtime_error("CGAL did not produce a valid Frechet interval");
    return result;
}
}

NB_MODULE(_frechet_distance, m)
{
    m.def("exceeds", &exceeds, "left"_a, "right"_a, "threshold"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("interval", &interval, "left"_a, "right"_a, "error"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
