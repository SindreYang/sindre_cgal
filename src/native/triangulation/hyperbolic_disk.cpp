#include "hyperbolic_disk_state.h"
#include <CGAL/Exact_circular_kernel_2.h>
#include <CGAL/Hyperbolic_Delaunay_triangulation_CK_traits_2.h>

NB_MODULE(_hyperbolic_disk,m)
{
    hyperbolic_disk::bind<CGAL::Hyperbolic_Delaunay_triangulation_CK_traits_2<CGAL::Exact_circular_kernel_2>>(m);
}
