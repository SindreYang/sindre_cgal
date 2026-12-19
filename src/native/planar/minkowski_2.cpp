// 通过原生精确卷积计算带孔多边形的 Minkowski 和。
#include "planar_region.h"
#include "types_std.h"
#include <CGAL/minkowski_sum_2.h>
#include <array>
#include <stdexcept>

namespace {
using namespace planar;

RegionSetRows sum(const RegionRows& a, const RegionRows& b, bool full_convolution)
{
    const auto lhs = read_region(a), rhs = read_region(b);
    if (full_convolution) {
        if (lhs.number_of_holes() || rhs.number_of_holes())
            throw std::invalid_argument("Full convolution requires operands without holes");
        return write_regions(std::array{
            CGAL::minkowski_sum_by_full_convolution_2(lhs.outer_boundary(), rhs.outer_boundary())});
    }
    return write_regions(std::array{CGAL::minkowski_sum_2(lhs, rhs)});
}
}

NB_MODULE(_minkowski_2, m)
{
    m.def("sum", &sum, "left"_a, "right"_a, "full_convolution"_a = false, nb::call_guard<nb::gil_scoped_release>());
}
