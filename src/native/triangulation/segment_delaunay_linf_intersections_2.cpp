// L∞ 线段 Delaunay 的原生交点与解析分段直线 Voronoi。
#include "segment_intersections_2.h"
#include <CGAL/Segment_Delaunay_graph_Linf_2.h>
#include <CGAL/Segment_Delaunay_graph_Linf_traits_2.h>

using Traits=CGAL::Segment_Delaunay_graph_Linf_traits_2<segment_intersections::Kernel>;
using Graph=CGAL::Segment_Delaunay_graph_Linf_2<Traits>;

NB_MODULE(_segment_delaunay_linf_intersections_2,m)
{
    segment_intersections::bind<Graph,true>(m);
}
