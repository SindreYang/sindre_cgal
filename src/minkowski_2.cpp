// 通过原生精确卷积计算带孔多边形的 Minkowski 和。
#include "planar_polygons.h"
#include "types_std.h"
#include <CGAL/Boolean_set_operations_2/Gps_polygon_validation.h>
#include <CGAL/minkowski_sum_2.h>
#include <array>

namespace {
using namespace planar;

Ring read_oriented_ring(const Matrix& rows, CGAL::Orientation want)
{
    auto ring = read_ring(rows);
    if (!ring.is_simple() || ring.orientation() == CGAL::COLLINEAR)
        throw std::invalid_argument("Minkowski sum requires simple nonzero-area rings");
    if (ring.orientation() != want) ring.reverse_orientation();
    return ring;
}

Region read_region(const RegionRows& rows)
{
    if (rows.empty()) throw std::invalid_argument("Expected an exterior ring");
    const auto outer = read_oriented_ring(rows.front(), CGAL::COUNTERCLOCKWISE);
    std::vector<Ring> holes;
    for (std::size_t i = 1; i < rows.size(); ++i)
        holes.push_back(read_oriented_ring(rows[i], CGAL::CLOCKWISE));
    Region region(outer, holes.begin(), holes.end());
    if (!CGAL::is_valid_polygon_with_holes(region, CGAL::Gps_segment_traits_2<Kernel>{}))
        throw std::invalid_argument("Invalid polygon with holes");
    return region;
}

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
