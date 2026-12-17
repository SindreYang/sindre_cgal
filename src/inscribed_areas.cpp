// 内接优化复用 CGAL 凸包和原生 k 边形、最大空矩形算法。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Largest_empty_iso_rectangle_2.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/extremal_polygon_2.h>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <tuple>

namespace {
using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Exact = CGAL::Exact_predicates_exact_constructions_kernel;
using Matrix = compas::RowMatrixXd;
using Indices = Eigen::VectorXi;
using P = Exact::Point_2;
using Bounds = Exact::Iso_rectangle_2;
using LargestRectangle = CGAL::Largest_empty_iso_rectangle_2<Exact>;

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
    if (k < (perimeter ? 2 : 3))
        throw std::invalid_argument("k must be at least two for perimeter, or three for area");
    // 周长的平方根由上游以浮点计算；极端尺度先拒绝，避免内部距离上溢或下溢。
    if (perimeter && points.size()) {
        const double span = std::max(points.col(0).maxCoeff() - points.col(0).minCoeff(),
                                     points.col(1).maxCoeff() - points.col(1).minCoeff());
        if (!(span >= 1e-140 && span <= 1e140))
            throw std::invalid_argument("Rescale coordinates before perimeter optimization");
    }
    return perimeter ? inscribed<K, true>(points, k) : inscribed<Exact, false>(points, k);
}

Bounds use_bounds(const Matrix& bounds)
{
    if (bounds.rows() != 2 || bounds.cols() != 2 || !bounds.allFinite() ||
        !(bounds.row(0).array() < bounds.row(1).array()).all())
        throw std::invalid_argument("Expected strictly increasing 2x2 rectangle bounds");
    return Bounds(P(bounds(0,0), bounds(0,1)), P(bounds(1,0), bounds(1,1)));
}

Matrix rectangle_rows(const Bounds& box)
{
    Matrix result(2, 2);
    result << CGAL::to_double(box.xmin()), CGAL::to_double(box.ymin()),
              CGAL::to_double(box.xmax()), CGAL::to_double(box.ymax());
    return result;
}

class EmptyRectangleState {
    Bounds region_;
    LargestRectangle native_;
public:
    explicit EmptyRectangleState(const Matrix& bounds)
        : region_(use_bounds(bounds)), native_(region_) {}
    EmptyRectangleState(const EmptyRectangleState&) = delete;
    EmptyRectangleState& operator=(const EmptyRectangleState&) = delete;

    bool insert(double x, double y)
    {
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::invalid_argument("Expected a finite obstacle point");
        const P p(x, y);
        if (region_.has_on_unbounded_side(p))
            throw std::invalid_argument("Point outside rectangle bounds");
        // 边界点不改变空矩形；它也不能与内部支撑点混为一谈。
        return native_.insert(p);
    }

    bool remove(double x, double y)
    {
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::invalid_argument("Expected a finite obstacle point");
        return native_.remove(P(x, y));
    }

    void clear() { native_.clear(); }

    Matrix points() const
    {
        // CGAL 内部的哨兵全在包围盒的 x 两端，已由原生 begin/end 排除。
        auto begin = native_.begin();
        const auto end = native_.end();
        Matrix output(std::distance(begin, end), 2);
        for (Eigen::Index i = 0; begin != end; ++begin, ++i) {
            output(i, 0) = CGAL::to_double(begin->x());
            output(i, 1) = CGAL::to_double(begin->y());
        }
        return output;
    }

    Matrix get() { return rectangle_rows(native_.get_largest_empty_iso_rectangle()); }

    std::tuple<Matrix, Matrix> with_support()
    {
        Matrix bounds = get();
        const auto support = native_.get_left_bottom_right_top();
        Matrix result(4, 2);
        result << CGAL::to_double(support.first.x()),  CGAL::to_double(support.first.y()),
                  CGAL::to_double(support.second.x()), CGAL::to_double(support.second.y()),
                  CGAL::to_double(support.third.x()),  CGAL::to_double(support.third.y()),
                  CGAL::to_double(support.fourth.x()), CGAL::to_double(support.fourth.y());
        return {std::move(bounds), std::move(result)};
    }
};

Matrix empty_rectangle(const Matrix& points, const Matrix& bounds)
{
    validate(points);
    EmptyRectangleState state(bounds);
    for (Eigen::Index i = 0; i < points.rows(); ++i)
        state.insert(points(i, 0), points(i, 1));
    return state.get();
}

}

NB_MODULE(_inscribed_areas, m)
{
    nb::class_<EmptyRectangleState>(m, "EmptyRectangleState")
        .def(nb::init<const Matrix&>(), "bounds"_a)
        .def("insert", &EmptyRectangleState::insert)
        .def("remove", &EmptyRectangleState::remove)
        .def("clear", &EmptyRectangleState::clear)
        .def("points", &EmptyRectangleState::points)
        .def("get", &EmptyRectangleState::get)
        .def("with_support", &EmptyRectangleState::with_support);
    m.def("optimize", &optimize, "points"_a, "k"_a, "perimeter"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("empty_rectangle", &empty_rectangle, "points"_a, "bounds"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
