// 三维原生 Delaunay 动态周期剖分。
#include "periodic_triangulation_3_state.h"
#include <CGAL/Periodic_3_Delaunay_triangulation_3.h>
#include <CGAL/Periodic_3_Delaunay_triangulation_traits_3.h>

using NativeDelaunay=CGAL::Periodic_3_Delaunay_triangulation_3<
    CGAL::Periodic_3_Delaunay_triangulation_traits_3<periodic::K>>;

NB_MODULE(_periodic_triangulation_3,m)
{
    periodic::bind_periodic_3<periodic::PeriodicTriangulation3<NativeDelaunay,false>>(m,"PeriodicDelaunay3");
}
