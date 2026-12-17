// 原生有状态球面 Delaunay：直接使用规定球面的坐标，不投影。
#include "spherical_triangulation_state.h"

void bind_direct_spherical_triangulation(nb::module_& m)
{
    using namespace spherical_state;
    register_state<State<CGAL::Delaunay_triangulation_on_sphere_traits_2<K>>>(m, "DirectSphericalTriangulation");
}
