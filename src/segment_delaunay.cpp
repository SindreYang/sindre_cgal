// 原生欧氏点/线段 Delaunay；共享站点映射与输入合法性检查。
#include "planar_segment_sites.h"
#include <CGAL/Segment_Delaunay_graph_2.h>
#include <CGAL/Segment_Delaunay_graph_filtered_traits_2.h>

namespace {
using Traits = CGAL::Segment_Delaunay_graph_filtered_traits_without_intersections_2<CGAL::Simple_cartesian<double>>;
using Graph = CGAL::Segment_Delaunay_graph_2<Traits>;
}

NB_MODULE(_segment_delaunay,m)
{
    compas::segment_sites::bind<compas::segment_sites::SegmentSiteGraph<Graph>>(m);
}
