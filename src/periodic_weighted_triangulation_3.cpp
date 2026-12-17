// 三维原生加权正则动态周期剖分，继承 CGAL 的隐藏和功率距离语义。
#include "periodic_triangulation_3_state.h"
#include <CGAL/Periodic_3_regular_triangulation_3.h>
#include <CGAL/Periodic_3_regular_triangulation_traits_3.h>

using NativeRegular=CGAL::Periodic_3_regular_triangulation_3<
    CGAL::Periodic_3_regular_triangulation_traits_3<periodic::K>>;

NB_MODULE(_periodic_weighted_triangulation_3,m)
{
    periodic::bind_periodic_3<periodic::PeriodicTriangulation3<NativeRegular,true>>(m,"PeriodicRegular3");
}
