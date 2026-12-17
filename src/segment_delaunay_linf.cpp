// 原生 L∞ 点/线段 Delaunay；输入来源及合法性合同与欧氏版本相同。
#include "planar_segment_sites.h"
#include <CGAL/Segment_Delaunay_graph_Linf_2.h>
#include <CGAL/Segment_Delaunay_graph_Linf_filtered_traits_2.h>

namespace {
using Traits = CGAL::Segment_Delaunay_graph_Linf_filtered_traits_without_intersections_2<CGAL::Simple_cartesian<double>>;
using Graph = CGAL::Segment_Delaunay_graph_Linf_2<Traits>;
}

NB_MODULE(_segment_delaunay_linf,m)
{
    compas::segment_sites::bind<compas::segment_sites::SegmentSiteGraph<Graph,true>>(m);
}
