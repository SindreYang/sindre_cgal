// CGAL 带权固定 Alpha 形状，使用原生正则剖分和加权谓词。
#include "fixed_alpha_shape_3_common.h"
#include <CGAL/Regular_triangulation_3.h>

namespace {
using namespace fixed_alpha_3;
using Info = CGAL::Triangulation_vertex_base_with_info_3<int, K, CGAL::Regular_triangulation_vertex_base_3<K>>;
using Vertex = CGAL::Fixed_alpha_shape_vertex_base_3<K, Info>;
using Cell = CGAL::Fixed_alpha_shape_cell_base_3<K, CGAL::Regular_triangulation_cell_base_3<K>>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, Cell>;
using Dt = CGAL::Regular_triangulation_3<K, Tds>;
using Native = FixedQuery<Dt>;
}

void bind_weighted_fixed_alpha_shape_3(nb::module_& m)
{
    auto py = nb::class_<Native>(m, "WeightedFixedAlphaShape3");
    py.def(nb::init<const Rows&, double, const Eigen::VectorXd&>(), "points"_a, "alpha"_a, "weights"_a);
    register_queries<Native>(py);
}
