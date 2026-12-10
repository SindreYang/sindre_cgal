// 精确扫描线：判定相交、提取事件点并按交点切分线段。
#include "planar_segments.h"
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Surface_sweep_2_algorithms.h>
#include <set>

namespace {
using namespace planar;
using Traits = CGAL::Arr_segment_traits_2<Kernel>;

std::vector<Traits::Curve_2> curves(const Matrix& rows)
{
    const auto segments = read_segments(rows);
    return {segments.begin(), segments.end()};
}

bool intersects(const Matrix& rows, bool include_shared_endpoints)
{
    const auto input = curves(rows);
    if (include_shared_endpoints) {
        // CGAL 6.2.1 的快速 visitor 会漏掉只有两端点相接的事件。
        std::set<Point,Kernel::Less_xy_2> seen;
        for (const auto& curve : input)
            if (!seen.insert(curve.left()).second || !seen.insert(curve.right()).second) return true;
    }
    return input.size() >= 2 &&
        CGAL::Surface_sweep_2::do_intersect(input.begin(),input.end(),false);
}

Matrix events(const Matrix& rows, bool endpoints)
{
    const auto input = curves(rows);
    std::vector<Point> output;
    if (!input.empty()) CGAL::compute_intersection_points(
        input.begin(),input.end(),std::back_inserter(output),endpoints);
    Matrix result(output.size(),2);
    RoundedVertices coordinates;
    for (Eigen::Index i = 0; i < result.rows(); ++i) {
        const auto [x,y] = coordinates(output[i]);
        result.row(i) << x,y;
    }
    return result;
}

Matrix split(const Matrix& rows, bool multiple)
{
    const auto input = curves(rows);
    std::vector<Traits::X_monotone_curve_2> output;
    if (!input.empty()) CGAL::compute_subcurves(
        input.begin(),input.end(),std::back_inserter(output),multiple);
    Matrix result(output.size(),4);
    RoundedVertices coordinates;
    for (Eigen::Index i = 0; i < result.rows(); ++i) {
        const auto [ax,ay] = coordinates(output[i].left());
        const auto [bx,by] = coordinates(output[i].right());
        result.row(i) << ax,ay,bx,by;
    }
    return result;
}
}

NB_MODULE(_segment_sweep, m)
{
    m.def("intersects", &intersects, "segments"_a, "shared_endpoints"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("events", &events, "segments"_a, "endpoints"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("split", &split, "segments"_a, "multiple"_a, nb::call_guard<nb::gil_scoped_release>());
}
