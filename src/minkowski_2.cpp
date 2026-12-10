// 通过原生精确卷积计算带孔多边形的 Minkowski 和。
#include "planar_region.h"
#include "types_std.h"
#include <CGAL/minkowski_sum_2.h>
#include <array>

namespace {
using namespace planar;

RegionSetRows sum(const RegionRows& a, const RegionRows& b)
{
    const auto lhs = read_region(a), rhs = read_region(b);
    return write_regions(std::array{CGAL::minkowski_sum_2(lhs, rhs)});
}
}

NB_MODULE(_minkowski_2, m)
{
    m.def("sum", &sum, "left"_a, "right"_a, nb::call_guard<nb::gil_scoped_release>());
}
