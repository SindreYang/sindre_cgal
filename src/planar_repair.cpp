// 二维自交轮廓修复；支持奇偶与非零绕数两类语义。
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
}
}
