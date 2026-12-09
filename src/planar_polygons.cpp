// 二维正则面域布尔运算，原生保持多个分量和孔。
#include "planar_polygons.h"
#include <CGAL/Polygon_set_2.h>
#include <CGAL/Boolean_set_operations_2/Gps_polygon_validation.h>
#include <iterator>
#include <list>

namespace {
using namespace planar;
using Set = CGAL::Polygon_set_2<Kernel>;
using Traits = CGAL::Gps_segment_traits_2<Kernel>;

Ring oriented(Ring ring, CGAL::Orientation want)
{
    if (!ring.is_simple() || ring.orientation() == CGAL::COLLINEAR) {
        throw std::invalid_argument("Boolean operations require simple nonzero-area rings; repair them first");
    }
    if (ring.orientation() != want) ring.reverse_orientation();
    return ring;
}

void fill(Set& result, const RegionSetRows& polygons)
{
    for (const auto& component : polygons) {
        if (component.empty()) throw std::invalid_argument("Missing exterior ring");
        const auto outer = oriented(read_ring(component.front()), CGAL::COUNTERCLOCKWISE);
        std::vector<Ring> holes;
        for (std::size_t i = 1; i < component.size(); ++i) {
            holes.push_back(oriented(read_ring(component[i]), CGAL::CLOCKWISE));
        }
        Region region(outer, holes.begin(), holes.end());
        if (!CGAL::is_valid_polygon_with_holes(region, Traits{})) {
            throw std::invalid_argument("Invalid polygon with holes");
        }
        result.join(region);
    }
}

RegionSetRows planar_boolean(const RegionSetRows& a, const RegionSetRows& b, const std::string& operation)
{
    Set lhs, rhs;
    fill(lhs, a);
    fill(rhs, b);
    if (operation == "union") lhs.join(rhs);
    else if (operation == "intersection") lhs.intersection(rhs);
    else if (operation == "difference") lhs.difference(rhs);
    else if (operation == "xor") lhs.symmetric_difference(rhs);
    else throw std::invalid_argument("Unsupported polygon operation");
    std::list<Region> regions;
    lhs.polygons_with_holes(std::back_inserter(regions));
    return write_regions(regions);
}
} // namespace

NB_MODULE(_planar_polygons, m)
{
    planar::bind_repair(m);
    m.def("boolean", &planar_boolean, "left"_a, "right"_a, "operation"_a);
}
