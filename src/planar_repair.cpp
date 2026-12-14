// 二维自交轮廓修复；多分量补齐原生奇偶规则。
#include "planar_polygons.h"
#include <CGAL/Polygon_repair/repair.h>

namespace planar {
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

    // 分量和孔环原样加入；不能用要求简单环的布尔规范化。
    m.def("repair_regions_even_odd", [](const RegionSetRows& input) {
        CGAL::Multipolygon_with_holes_2<Kernel> regions;
        for (const auto& rows : input) {
            if (rows.empty()) throw std::invalid_argument("Expected an outer ring in each polygon");
            auto outer = read_ring(rows.front());
            std::vector<Ring> holes;
            holes.reserve(rows.size() - 1);
            for (std::size_t i = 1; i < rows.size(); ++i) {
                holes.push_back(read_ring(rows[i]));
            }
            regions.add_polygon_with_holes(Region(outer, holes.begin(), holes.end()));
        }
        return write_regions(CGAL::Polygon_repair::repair(
            regions, CGAL::Polygon_repair::Even_odd_rule{}).polygons_with_holes());
    }, "polygons"_a);
}
}
