// CGAL 非加权固定 Alpha 形状，使用真正的 Fixed_alpha_shape_3。
#include "fixed_alpha_shape_3_common.h"
#include <CGAL/Delaunay_triangulation_3.h>

namespace {
using namespace fixed_alpha_3;
using Info = CGAL::Triangulation_vertex_base_with_info_3<int, K>;
using Vertex = CGAL::Fixed_alpha_shape_vertex_base_3<K, Info>;
using Cell = CGAL::Fixed_alpha_shape_cell_base_3<K>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, Cell>;
using Dt = CGAL::Delaunay_triangulation_3<K, Tds>;
using Native = FixedQuery<Dt>;
}

void bind_weighted_fixed_alpha_shape_3(nb::module_& m);
NB_MODULE(_fixed_alpha_shape_3, m)
{
    auto py = nb::class_<Native>(m, "FixedAlphaShape3");
    py.def(nb::init<const Rows&, double, const Eigen::VectorXd&>(), "points"_a, "alpha"_a, "weights"_a);
    register_queries<Native>(py);
    bind_weighted_fixed_alpha_shape_3(m);
}
