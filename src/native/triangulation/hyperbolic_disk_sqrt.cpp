#include "hyperbolic_disk_state.h"
#include <CGAL/Hyperbolic_Delaunay_triangulation_traits_2.h>

NB_MODULE(_hyperbolic_disk_sqrt,m)
{
    hyperbolic_disk::bind<CGAL::Hyperbolic_Delaunay_triangulation_traits_2<>>(m);
}
