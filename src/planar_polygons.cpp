// 二维正则面域布尔运算，原生保持多个分量和孔。
#include "planar_region.h"
#include <CGAL/Polygon_set_2.h>
#include <iterator>
#include <list>

namespace {
using namespace planar;
using Set = CGAL::Polygon_set_2<Kernel>;
void fill(Set& result, const RegionSetRows& polygons)
{
    for (const auto& component : polygons) result.join(read_region(component));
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
