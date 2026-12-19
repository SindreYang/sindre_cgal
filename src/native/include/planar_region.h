// 共用精确带孔面域校验，统一外环和孔的绕序。
#pragma once
#include "planar_polygons.h"
#include <CGAL/Gps_segment_traits_2.h>
#include <CGAL/Boolean_set_operations_2/Gps_polygon_validation.h>

namespace planar {
inline Ring read_oriented_ring(const Matrix& rows, CGAL::Orientation want)
{
    auto ring = read_ring(rows);
    if (!ring.is_simple() || ring.orientation() == CGAL::COLLINEAR)
        throw std::invalid_argument("Expected simple nonzero-area rings; repair them first");
    if (ring.orientation() != want) ring.reverse_orientation();
    return ring;
}

inline Region read_region(const RegionRows& rows)
{
    if (rows.empty()) throw std::invalid_argument("Missing exterior ring");
    const auto outer = read_oriented_ring(rows.front(), CGAL::COUNTERCLOCKWISE);
    std::vector<Ring> holes;
    for (std::size_t i = 1; i < rows.size(); ++i)
        holes.push_back(read_oriented_ring(rows[i], CGAL::CLOCKWISE));
    Region region(outer, holes.begin(), holes.end());
    if (!CGAL::is_valid_polygon_with_holes(region, CGAL::Gps_segment_traits_2<Kernel>{}))
        throw std::invalid_argument("Invalid polygon with holes");
    return region;
}
}
