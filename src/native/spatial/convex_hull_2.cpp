// CGAL 二维凸包的显式原生策略、链、开折线与精确凸性谓词。
#include "compas.h"
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_sweep_2_algorithms.h>
#include <CGAL/ch_akl_toussaint.h>
#include <CGAL/ch_bykat.h>
#include <CGAL/ch_eddy.h>
#include <CGAL/ch_graham_andrew.h>
#include <CGAL/ch_jarvis.h>
#include <CGAL/ch_melkman.h>
#include <CGAL/ch_selected_extreme_points_2.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/convexity_check_2.h>
#include <algorithm>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using K = CGAL::Exact_predicates_exact_constructions_kernel;
using P = K::Point_2;
using Rows = compas::RowMatrixXd;
using Points = std::vector<P>;
using Ids = Eigen::VectorXi;

class Input {
    std::map<P, int, K::Less_xy_2> id_;
public:
    Points points;
    explicit Input(const Rows& rows, bool ordered = false)
    {
        if (rows.cols() != 2 || rows.rows() > (std::numeric_limits<int>::max)() || !rows.allFinite())
            throw std::invalid_argument("Expected finite (N, 2) coordinates and int32 row IDs");
        points.reserve(rows.rows());
        for (Eigen::Index i = 0; i < rows.rows(); ++i) {
            const P p(rows(i, 0), rows(i, 1));
            const auto inserted = id_.try_emplace(p, static_cast<int>(i)).second;
            if (ordered || inserted) points.push_back(p);
        }
    }

    bool has_duplicates() const { return id_.size() != points.size(); }
    Ids as_indices(const Points& selected) const
    {
        Ids out(selected.size());
        for (std::size_t i = 0; i < selected.size(); ++i) out(i) = id_.at(selected[i]);
        return out;
    }
};

void check_polyline(const Input& input)
{
    if (input.has_duplicates())
        throw std::invalid_argument("Melkman needs distinct vertices in an open ordered polyline");
    const auto& points = input.points;
    if (points.size() < 3) return;
    using Traits = CGAL::Arr_segment_traits_2<K>;
    std::vector<Traits::X_monotone_curve_2> edges;
    edges.reserve(points.size() - 1);
    for (std::size_t i = 1; i < points.size(); ++i) {
        if (i >= 2 && CGAL::collinear(points[i-2], points[i-1], points[i]) &&
            !CGAL::collinear_are_ordered_along_line(points[i-2], points[i-1], points[i]))
            throw std::invalid_argument("Melkman polyline must not reverse along a segment");
        edges.emplace_back(points[i-1], points[i]);
    }
    Traits traits;
    // 只有相邻边的共同端点允许；重复端点已排除，精确扫掠同时拒绝交叉、T 接触与重叠。
    if (CGAL::Surface_sweep_2::do_intersect(edges.begin(), edges.end(), false, traits))
        throw std::invalid_argument("Melkman requires a simple polyline without intersections");
}

Ids hull(const Rows& rows, const std::string& method)
{
    if (method != "bykat" && method != "akl_toussaint" && method != "graham_andrew" &&
        method != "jarvis" && method != "eddy" && method != "melkman")
        throw std::invalid_argument("Unknown explicit planar convex hull method");
    Input input(rows, method == "melkman");
    auto first = input.points.cbegin(), last = input.points.cend();
    if (method == "melkman") check_polyline(input);
    if (input.points.size() < 2) return input.as_indices(input.points);
    Points output;
    auto add = std::back_inserter(output);
    if (method == "bykat") CGAL::ch_bykat(first, last, add, K());
    else if (method == "akl_toussaint") CGAL::ch_akl_toussaint(first, last, add, K());
    else if (method == "graham_andrew") CGAL::ch_graham_andrew(first, last, add, K());
    else if (method == "jarvis") CGAL::ch_jarvis(first, last, add, K());
    else if (method == "eddy") CGAL::ch_eddy(first, last, add, K());
    else CGAL::ch_melkman(first, last, add, K());
    return input.as_indices(output);
}

Ids hull_chain(const Rows& rows, bool upper)
{
    Input input(rows);
    if (input.points.size() <= 1) return input.as_indices(input.points);
    Points result;
    const auto first = input.points.cbegin(), last = input.points.cend();
    if (upper) CGAL::upper_hull_points_2(first, last, std::back_inserter(result), K());
    else CGAL::lower_hull_points_2(first, last, std::back_inserter(result), K());
    return input.as_indices(result);
}

Ids jarvis_arc(const Rows& rows, int start, int stop)
{
    Input input(rows);
    if (start < 0 || stop < 0 || start >= rows.rows() || stop >= rows.rows())
        throw std::invalid_argument("Jarvis endpoints must be valid original vertex IDs");
    const P a(rows(start, 0), rows(start, 1)), b(rows(stop, 0), rows(stop, 1));
    const auto first = input.points.cbegin(), last = input.points.cend();
    Points extremes;
    CGAL::convex_hull_2(first, last, std::back_inserter(extremes), K());
    if (std::find(extremes.begin(), extremes.end(), a) == extremes.end() ||
        std::find(extremes.begin(), extremes.end(), b) == extremes.end())
        throw std::invalid_argument("Jarvis endpoints must be extreme points of the full hull");
    if (extremes.size() == 1) return input.as_indices(extremes);
    Points out;
    CGAL::ch_jarvis_march(first, last, a, b, std::back_inserter(out), K());
    return input.as_indices(out);
}

Ids graham_scan(const Rows& rows)
{
    const Input input(rows, true);
    const auto& p = input.points;
    const K::Less_xy_2 less;
    if (p.size() < 2 || input.has_duplicates() ||
        !(std::is_sorted(p.begin(), p.end(), less) || std::is_sorted(p.rbegin(), p.rend(), less)))
        throw std::invalid_argument("Graham-Andrew scan needs distinct points in increasing or decreasing lexicographic order");
    Points out;
    CGAL::ch_graham_andrew_scan(p.begin(), p.end(), std::back_inserter(out), K());
    return input.as_indices(out);
}

Ids directional(const Rows& rows)
{
    const Input input(rows);
    if (input.points.empty())
        throw std::invalid_argument("Directional extrema need one or more points");
    Points::const_iterator n, s, w, e;
    CGAL::ch_nswe_point(input.points.begin(), input.points.end(), n, s, w, e, K());
    return input.as_indices({*n, *s, *w, *e});
}

bool strongly_convex(const Rows& rows, bool clockwise)
{
    const Input input(rows, true);
    if (input.points.size()<3 || input.has_duplicates()) return false;
    const auto first = input.points.begin(), last = input.points.end();
    return clockwise ? CGAL::is_cw_strongly_convex_2(first, last, K())
                     : CGAL::is_ccw_strongly_convex_2(first, last, K());
}
} // namespace

NB_MODULE(_convex_hull_2, m)
{
    m.def("get_hull", &hull, "points"_a, "method"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("get_chain", &hull_chain, "points"_a, "upper"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("get_jarvis_arc", &jarvis_arc, "points"_a, "start"_a, "stop"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("get_graham_scan", &graham_scan, "points"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("get_directional_extreme_indices", &directional, "points"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("is_strongly_convex", &strongly_convex, "points"_a, "clockwise"_a, nb::call_guard<nb::gil_scoped_release>());
}
