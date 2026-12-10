// 用 CGAL Number_types 的精确二进制数与原生区间计算点对距离及阈值关系。
#include "compas.h"

#include <CGAL/Interval_nt.h>
#include <CGAL/MP_Float.h>
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace {

using Exact = CGAL::MP_Float;
using VRef = Eigen::Ref<const compas::RowMatrixXd>;
using RRef = Eigen::Ref<const Eigen::VectorXd>;
using Bounds = Eigen::Matrix<double, Eigen::Dynamic, 2, Eigen::RowMajor>;
using Compare = Eigen::Matrix<std::int8_t, Eigen::Dynamic, 1>;

static_assert(sizeof(double) == sizeof(std::uint64_t) && std::numeric_limits<double>::is_iec559);

void validate(VRef a, VRef b)
{
    if ((a.cols() != 2 && a.cols() != 3) || a.cols() != b.cols() || a.rows() != b.rows()
        || !a.allFinite() || !b.allFinite())
        throw std::invalid_argument("Expected matching finite Nx2 or Nx3 point rows");
}

Exact squared_distance(VRef a, VRef b, Eigen::Index row)
{
    Exact squared(0);
    for (Eigen::Index j = 0; j < a.cols(); ++j) {
        if (a(row, j) != b(row, j)) {
            const auto delta = Exact(a(row, j)) - Exact(b(row, j));
            squared += delta * delta;
        }
    }
    return squared;
}

// 将极值拆为两个可表示的二进制幂；平方及缩放均保持精确。
Exact power_of_two(int exponent)
{
    const int head = std::clamp(exponent, -1022, 1023);
    return Exact(std::scalbn(1.0, head)) * Exact(std::scalbn(1.0, exponent - head));
}

int compare_radius(const Exact& squared, double radius)
{
    if (std::isinf(radius))
        return -1;
    const Exact exact_radius(radius);
    const auto r2 = exact_radius * exact_radius;
    return static_cast<int>(CGAL::compare(squared, r2));
}

std::pair<double, double> bound_radius(const Exact& squared, int exponent)
{
    if (squared.is_zero())
        return {0.0, 0.0};

    // 先缩放，再取 CGAL 原生区间和平方根，避免平方先溢出/下溢。
    const Exact scale = power_of_two(-exponent);
    const auto scaled = squared * scale * scale;
    const CGAL::Interval_nt<> interval(CGAL::to_interval(scaled));
    const auto guess = CGAL::sqrt(interval);
    const auto inf = (std::numeric_limits<double>::infinity)();
    const auto inf_key = std::bit_cast<std::uint64_t>(inf);
    std::uint64_t low = 0, high = inf_key;
    const auto narrow = [&](double candidate) {
        if (!std::isfinite(candidate) || candidate <= 0.0)
            return;
        const auto key = std::bit_cast<std::uint64_t>(candidate);
        const int side = compare_radius(squared, candidate);
        if (side >= 0) low = (std::max)(low, key);
        if (side <= 0) high = (std::min)(high, key);
    };

    // 即使中间区间或 ldexp 的向外舍入无效，原精度平方比较仍认证端点。
    if (std::isfinite(guess.inf()) && guess.inf() >= 0.0)
        narrow(std::scalbn(guess.inf(), exponent));
    if (std::isfinite(guess.sup()) && guess.sup() >= 0.0)
        narrow(std::scalbn(guess.sup(), exponent));
    if (high > low + 1) {
        if (high < inf_key)
            narrow(std::bit_cast<double>(high - 1));
        if (high > low + 1)
            narrow(std::bit_cast<double>(low + 1));
    }
    while (high > low + 1)
        narrow(std::bit_cast<double>(low + (high - low) / 2));

    return {std::bit_cast<double>(low), std::bit_cast<double>(high)};
}

Bounds get_bounds(VRef a, VRef b)
{
    validate(a, b);
    Bounds result(a.rows(), 2);
    for (Eigen::Index i = 0; i < a.rows(); ++i) {
        double magnitude = 0.0;
        for (Eigen::Index j = 0; j < a.cols(); ++j)
            if (a(i, j) != b(i, j))
                magnitude = (std::max)({magnitude, std::abs(a(i, j)), std::abs(b(i, j))});
        const auto [low, high] = bound_radius(squared_distance(a, b, i), magnitude == 0.0 ? 0 : std::ilogb(magnitude));
        result.row(i) << low, high;
    }
    return result;
}

Compare compare_distances(VRef a, VRef b, RRef radius)
{
    validate(a, b);
    if ((radius.size() != 1 && radius.size() != a.rows()) || !radius.allFinite() || (radius.array() < 0.0).any())
        throw std::invalid_argument("Expected one finite nonnegative radius or one per point pair");
    Compare result(a.rows());
    for (Eigen::Index i = 0; i < a.rows(); ++i)
        result(i) = static_cast<std::int8_t>(compare_radius(squared_distance(a, b, i), radius(radius.size() == 1 ? 0 : i)));
    return result;
}

} // namespace

NB_MODULE(_point_distance_bounds, m)
{
    m.def("get_bounds", &get_bounds, "left"_a, "right"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("compare_distances", &compare_distances, "left"_a, "right"_a, "radius"_a, nb::call_guard<nb::gil_scoped_release>());
}
