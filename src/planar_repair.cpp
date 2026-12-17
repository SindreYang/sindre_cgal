// 二维自交轮廓修复；多分量补齐原生奇偶规则。
#include "planar_region.h"
#include <CGAL/Polygon_repair/repair.h>

namespace planar {
namespace {
Region read_raw_region(const RegionRows& rows,bool validate)
{
    if (rows.empty()) throw std::invalid_argument("Expected an outer ring in each polygon");
    auto outer=read_ring(rows.front());
    std::vector<Ring> holes;
    holes.reserve(rows.size()-1);
    for (std::size_t i=1;i<rows.size();++i) holes.push_back(read_ring(rows[i]));
    if (validate) {
        if (!outer.is_simple() || outer.orientation()!=CGAL::COUNTERCLOCKWISE)
            throw std::invalid_argument("Nonzero multipolygon requires a simple counterclockwise exterior");
        for (const auto& hole:holes)
            if (!hole.is_simple() || hole.orientation()!=CGAL::CLOCKWISE)
                throw std::invalid_argument("Nonzero multipolygon requires simple clockwise holes");
    }
    Region region(outer,holes.begin(),holes.end());
    if (validate && !CGAL::is_valid_polygon_with_holes(region,CGAL::Gps_segment_traits_2<Kernel>{}))
        throw std::invalid_argument("Nonzero multipolygon requires each component to be a valid polygon with holes");
    return region;
}

bool has_plane_area(const Region& region)
{
    // Winding::label 假定二维拓扑。允许有正、负绕数的自交环，不以净签名面积判定。
    const auto& origin=region.outer_boundary()[0];
    auto direction=origin;
    const auto check=[&](const Ring& ring) {
        for (const auto& p:ring) {
            if (direction==origin) direction=p;
            else if (CGAL::orientation(origin,direction,p)!=CGAL::COLLINEAR) return true;
        }
        return false;
    };
    if (check(region.outer_boundary())) return true;
    for (auto it=region.holes_begin();it!=region.holes_end();++it)
        if (check(*it)) return true;
    return false;
}
} // namespace

void bind_repair(nb::module_& m)
{
    m.def("repair", [](const Matrix& rows, bool nonzero) {
        auto ring = read_ring(rows);
        if (nonzero) {
            return write_regions(CGAL::Polygon_repair::repair(
                ring, CGAL::Polygon_repair::Non_zero_rule{}).polygons_with_holes());
        }
        return write_regions(CGAL::Polygon_repair::repair(
            ring, CGAL::Polygon_repair::Even_odd_rule{}).polygons_with_holes());
    }, "ring"_a, "nonzero"_a);

    m.def("repair_region", [](const RegionRows& input,bool nonzero) {
        const auto region=read_raw_region(input,false);
        if (nonzero) {
            if (!has_plane_area(region)) return RegionSetRows{};
            return write_regions(CGAL::Polygon_repair::repair(
                region,CGAL::Polygon_repair::Non_zero_rule{}).polygons_with_holes());
        }
        return write_regions(CGAL::Polygon_repair::repair(
            region,CGAL::Polygon_repair::Even_odd_rule{}).polygons_with_holes());
    }, "polygon"_a, "nonzero"_a);

    // 维持旧奇偶入口：原样加入分量和孔，不能进行要求简单环的规范化。
    m.def("repair_regions_even_odd", [](const RegionSetRows& input) {
        CGAL::Multipolygon_with_holes_2<Kernel> regions;
        for (const auto& rows : input) regions.add_polygon_with_holes(read_raw_region(rows,false));
        return write_regions(CGAL::Polygon_repair::repair(
            regions,CGAL::Polygon_repair::Even_odd_rule{}).polygons_with_holes());
    }, "polygons"_a);

    m.def("repair_regions_nonzero", [](const RegionSetRows& input) {
        if (input.empty()) return RegionSetRows{};
        CGAL::Multipolygon_with_holes_2<Kernel> regions;
        for (const auto& rows : input) regions.add_polygon_with_holes(read_raw_region(rows,true));
        return write_regions(CGAL::Polygon_repair::repair(
            regions,CGAL::Polygon_repair::Non_zero_rule{}).polygons_with_holes());
    }, "polygons"_a);
}
}
