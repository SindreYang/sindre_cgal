// 原生有状态球面 Delaunay：径向投影输入。
#include "spherical_triangulation_state.h"

void bind_direct_spherical_triangulation(nb::module_& m);
NB_MODULE(_spherical_triangulation_state, m)
{
    using namespace spherical_state;
    register_state<State<CGAL::Projection_on_sphere_traits_3<K>>>(m, "ProjectedSphericalTriangulation");
    bind_direct_spherical_triangulation(m);
}
