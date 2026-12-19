// CGAL 三维周期 Alpha 形状的带权正则模式。
#include "periodic_alpha_shape_3_common.h"
#include <CGAL/Periodic_3_regular_triangulation_3.h>
#include <CGAL/Periodic_3_regular_triangulation_traits_3.h>

namespace {
using namespace periodic_alpha;
using Gt = CGAL::Periodic_3_regular_triangulation_traits_3<K>;
using PVb = CGAL::Periodic_3_triangulation_ds_vertex_base_3<>;
using Vb = CGAL::Alpha_shape_vertex_base_3<Gt, CGAL::Regular_triangulation_vertex_base_3<Gt, PVb>,
                                          CGAL::Tag_false, CGAL::Tag_true>;
using PCb = CGAL::Periodic_3_triangulation_ds_cell_base_3<>;
using Cb = CGAL::Alpha_shape_cell_base_3<Gt, CGAL::Regular_triangulation_cell_base_3<Gt, PCb>,
                                        CGAL::Tag_false, CGAL::Tag_true>;
using Tds = CGAL::Triangulation_data_structure_3<Vb, Cb>;
using Tri = CGAL::Periodic_3_regular_triangulation_3<Gt, Tds>;
}

void bind_weighted_periodic_alpha_shape_3(nb::module_& m)
{
    register_periodic_alpha_3<PeriodicAlpha3<Tri>>(m, "WeightedPeriodicAlphaShape3");
}
