// CGAL 广义重心坐标，按原多边形顶点顺序输出批量插值权重。
#include "compas.h"

#include <CGAL/Barycentric_coordinates_2/Discrete_harmonic_coordinates_2.h>
#include <CGAL/Barycentric_coordinates_2/Mean_value_coordinates_2.h>
#include <CGAL/Barycentric_coordinates_2/Wachspress_coordinates_2.h>
#include <CGAL/Polygon_2_algorithms.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace BC = CGAL::Barycentric_coordinates;
using Kernel = compas::Kernel;
using Point = Kernel::Point_2;
using Ring = std::vector<Point>;
using Matrix = compas::RowMatrixXd;
using Input = Eigen::Ref<const Matrix>;

// 各种原生方法共享输入域判断、方向映射与结果校验。
template<class Coordinates>
Matrix evaluate(const Ring& ring, Input queries, bool reversed, BC::Computation_policy_2 policy)
{
    Coordinates compute(ring, policy);
    const Eigen::Index n = static_cast<Eigen::Index>(ring.size());
    Matrix out(queries.rows(), n);
    std::vector<double> row;
    row.reserve(ring.size());
    for (Eigen::Index i = 0; i < queries.rows(); ++i) {
        const Point q(queries(i, 0), queries(i, 1));
        if (CGAL::bounded_side_2(ring.begin(), ring.end(), q, Kernel()) == CGAL::ON_UNBOUNDED_SIDE) {
            out.row(i).setConstant((std::numeric_limits<double>::quiet_NaN)());
            continue;
        }
        row.clear();
        compute(q, std::back_inserter(row));
        if (row.size() != ring.size()) {
            throw std::runtime_error("CGAL returned incomplete polygon coordinates");
        }
        for (Eigen::Index k = 0; k < n; ++k) {
            out(i, reversed ? n - 1 - k : k) = row[k];
        }
        if (!out.row(i).allFinite() || std::abs(out.row(i).sum() - 1.0) > 1e-8) {
            throw std::runtime_error("CGAL returned unstable polygon coordinates");
        }
    }
    return out;
}

Matrix polygon_weights(Input polygon, Input queries, const std::string& method, const std::string& policy_name)
{
    const auto policy = policy_name == "precise" ? BC::Computation_policy_2::PRECISE_WITH_EDGE_CASES
        : policy_name == "fast" ? BC::Computation_policy_2::FAST_WITH_EDGE_CASES
        : throw std::invalid_argument("Unknown polygon coordinate policy; expected precise or fast");
    const bool mean_value = method == "mean_value";
    const bool wachspress = method == "wachspress";
    if (!mean_value && !wachspress && method != "discrete_harmonic") {
        throw std::invalid_argument("Unknown polygon coordinate method");
    }
    if (polygon.cols() != 2 || queries.cols() != 2 || polygon.rows() < 3 ||
        !polygon.allFinite() || !queries.allFinite()) {
        throw std::invalid_argument("Expected a finite Nx2 polygon and Qx2 queries");
    }
    if (queries.rows() > (std::numeric_limits<Eigen::Index>::max)() / polygon.rows() / static_cast<Eigen::Index>(sizeof(double))) {
        throw std::overflow_error("Polygon coordinate output exceeds the array size limit");
    }
    Ring ring;
    ring.reserve(polygon.rows());
    for (Eigen::Index i = 0; i < polygon.rows(); ++i) {
        ring.emplace_back(polygon(i, 0), polygon(i, 1));
    }
    if (std::set<Point>(ring.begin(), ring.end()).size() != ring.size() ||
        !CGAL::is_simple_2(ring.begin(), ring.end(), Kernel())) {
        throw std::invalid_argument("Expected a simple polygon with distinct vertices");
    }
    const auto orient = CGAL::orientation_2(ring.begin(), ring.end(), Kernel());
    if (orient == CGAL::COLLINEAR) {
        throw std::invalid_argument("Expected a polygon with nonzero area");
    }
    const bool reversed = orient == CGAL::CLOCKWISE;
    if (reversed) {
        std::reverse(ring.begin(), ring.end());
    }
    if (!mean_value) {
        for (std::size_t i = 0, n = ring.size(); i < n; ++i) {
            if (CGAL::orientation(ring[i], ring[(i + 1) % n], ring[(i + 2) % n]) != CGAL::LEFT_TURN) {
                throw std::invalid_argument("This coordinate method requires a strictly convex polygon");
            }
        }
    }

    if (mean_value) {
        return evaluate<BC::Mean_value_coordinates_2<Ring, Kernel>>(ring, queries, reversed, policy);
    }
    if (wachspress) {
        return evaluate<BC::Wachspress_coordinates_2<Ring, Kernel>>(ring, queries, reversed, policy);
    }
    return evaluate<BC::Discrete_harmonic_coordinates_2<Ring, Kernel>>(ring, queries, reversed, policy);
}
} // namespace

NB_MODULE(_polygon_barycentric_2, m)
{
    using namespace nanobind::literals;
    m.def("weights", &polygon_weights, "polygon"_a, "queries"_a, "method"_a, "policy"_a = "precise");
}
