// 内接优化复用 CGAL 凸包和原生 k 边形、最大空矩形算法。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Largest_empty_iso_rectangle_2.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/extremal_polygon_2.h>
#include <iterator>
#include <limits>
#include <map>

namespace {
using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Exact = CGAL::Exact_predicates_exact_constructions_kernel;
using Matrix = compas::RowMatrixXd;
using Indices = Eigen::VectorXi;

void validate(const Matrix& points)
{
    if (points.cols() != 2 || !points.allFinite() ||
        points.rows() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Expected finite Nx2 points with int32-compatible indices");
}

template<class Kernel, bool perimeter>
Indices inscribed(const Matrix& rows, int k)
{
    using Point = typename Kernel::Point_2;
    std::vector<Point> points, hull, chosen;
    std::map<Point, int, typename Kernel::Less_xy_2> indices;
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        const Point p(rows(i,0), rows(i,1));
        if (indices.emplace(p, static_cast<int>(i)).second) points.push_back(p);
    }
    CGAL::convex_hull_2(points.begin(), points.end(), std::back_inserter(hull), Kernel{});
    if (hull.size() < static_cast<std::size_t>(k))
        throw std::invalid_argument("k exceeds the number of distinct convex hull vertices");
    if (hull.size() == static_cast<std::size_t>(k)) chosen = hull;
    else if constexpr (perimeter) {
        CGAL::maximum_perimeter_inscribed_k_gon_2(hull.begin(), hull.end(), k, std::back_inserter(chosen));
    } else {
        CGAL::maximum_area_inscribed_k_gon_2(hull.begin(), hull.end(), k, std::back_inserter(chosen));
    }
    if (chosen.size() != static_cast<std::size_t>(k))
        throw std::runtime_error("CGAL returned an unexpected vertex count");
    Indices result(k);
    for (int i = 0; i < k; ++i) result(i) = indices.at(chosen[i]);
    return result;
}

Indices optimize(const Matrix& points, int k, bool perimeter)
{
    validate(points);
    if (k < 3) throw std::invalid_argument("k must be at least three");
    // 周长的平方根由上游以浮点计算；极端尺度先拒绝，避免内部距离上溢或下溢。
    if (perimeter && points.size()) {
        const double span = std::max(points.col(0).maxCoeff() - points.col(0).minCoeff(),
                                     points.col(1).maxCoeff() - points.col(1).minCoeff());
        if (!(span >= 1e-140 && span <= 1e140))
            throw std::invalid_argument("Rescale coordinates before perimeter optimization");
    }
    return perimeter ? inscribed<K, true>(points, k) : inscribed<Exact, false>(points, k);
}

Matrix empty_rectangle(const Matrix& points, const Matrix& bounds)
{
    validate(points);
    if (bounds.rows() != 2 || bounds.cols() != 2 || !bounds.allFinite() ||
        !(bounds.row(0).array() < bounds.row(1).array()).all())
        throw std::invalid_argument("Expected strictly increasing 2x2 rectangle bounds");
    using P = Exact::Point_2;
    const Exact::Iso_rectangle_2 region(P(bounds(0,0), bounds(0,1)), P(bounds(1,0), bounds(1,1)));
    CGAL::Largest_empty_iso_rectangle_2<Exact> algorithm(region);
    for (Eigen::Index i = 0; i < points.rows(); ++i) {
        const P p(points(i,0), points(i,1));
        if (region.has_on_unbounded_side(p)) throw std::invalid_argument("Point outside rectangle bounds");
        if (region.has_on_bounded_side(p)) algorithm.insert(p);
    }
    const auto box = algorithm.get_largest_empty_iso_rectangle();
    Matrix result(2,2);
    result << CGAL::to_double(box.xmin()), CGAL::to_double(box.ymin()),
              CGAL::to_double(box.xmax()), CGAL::to_double(box.ymax());
    return result;
}
}

NB_MODULE(_inscribed_areas, m)
{
    m.def("optimize", &optimize, "points"_a, "k"_a, "perimeter"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("empty_rectangle", &empty_rectangle, "points"_a, "bounds"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
