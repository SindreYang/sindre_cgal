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
Eigen::VectorXi polygon_point_relation(const RegionSetRows& polygons, const Matrix& points)
{
    if (points.cols() != 2 || !points.allFinite())
        throw std::invalid_argument("Expected finite Nx2 query points");

    Set regions;
    fill(regions, polygons);
    Eigen::VectorXi result(points.rows());
    for (Eigen::Index i = 0; i < points.rows(); ++i) {
        const auto side = regions.oriented_side(Kernel::Point_2(points(i,0), points(i,1)));
        result(i) = side == CGAL::ON_POSITIVE_SIDE ? 1 :
                    (side == CGAL::ON_ORIENTED_BOUNDARY ? 0 : -1);
    }
    return result;
}
} // namespace

NB_MODULE(_planar_polygons, m)
{
    planar::bind_repair(m);
    m.def("boolean", &planar_boolean, "left"_a, "right"_a, "operation"_a);
    m.def("point_relation", &polygon_point_relation, "polygons"_a, "points"_a);
}
