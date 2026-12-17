// 真正使用 CGAL 的层次式 Fast_location，不用普通定位冒名。
#include "tri3_common.h"
#include <CGAL/Delaunay_triangulation_3.h>

namespace {
using namespace tri3;
using Vertex = CGAL::Triangulation_vertex_base_with_info_3<int, K>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, CGAL::Delaunay_triangulation_cell_base_3<K>>;
using Tr = CGAL::Delaunay_triangulation_3<K, Tds, CGAL::Fast_location>;

struct FastLocation : IndexedUnweighted<Tr> {
    explicit FastLocation(const Rows& rows) : IndexedUnweighted(rows) {}
    Location get_location(const Row& row) const { return locate(tr_, point(row)); }
};
}

void bind_fast_triangulation_3(nb::module_& m)
{
    nb::class_<FastLocation>(m, "FastTriangulation3")
        .def(nb::init<const Rows&>(), "points"_a)
        .def("get_dimension", [](const FastLocation& s) { return s.get_dimension(); })
        .def("get_finite_cells", [](const FastLocation& s) { return s.get_finite_cells(); })
        .def("get_location", &FastLocation::get_location, "point"_a);
}
