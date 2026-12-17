// 欧氏线段 Delaunay 的交点和拆分使用原生支持相交的 exact-rational traits。
#include "segment_intersections_2.h"
#include <CGAL/Segment_Delaunay_graph_2.h>
#include <CGAL/Segment_Delaunay_graph_traits_2.h>

using Traits=CGAL::Segment_Delaunay_graph_traits_2<segment_intersections::Kernel>;
using Graph=CGAL::Segment_Delaunay_graph_2<Traits>;

NB_MODULE(_segment_delaunay_intersections_2,m)
{
    segment_intersections::bind<Graph,false>(m);
}
