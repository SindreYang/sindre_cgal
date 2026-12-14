// 精确构造带孔、凹多边形的正则视域。
#include "planar_region.h"
#include <CGAL/Arr_naive_point_location.h>
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Arrangement_2.h>
#include <CGAL/Triangular_expansion_visibility_2.h>
#include <CGAL/Rotational_sweep_visibility_2.h>
#include <CGAL/Simple_polygon_visibility_2.h>
#include <variant>

namespace {
using namespace planar;
using Traits = CGAL::Arr_segment_traits_2<Kernel>;
using Arrangement = CGAL::Arrangement_2<Traits>;
using Point = Kernel::Point_2;
using Segment = Kernel::Segment_2;
using Edge = Arrangement::Halfedge_const_handle;
using Face = Arrangement::Face_const_handle;

bool faces_region(Edge h, const std::vector<Segment>& boundary)
{
    const auto& a = h->source()->point();
    const auto& b = h->target()->point();
    const auto cmp = Kernel{}.compare_xy_2_object();
    for (const auto& s : boundary)
        if (s.has_on(a) && s.has_on(b) && cmp(a,b) == cmp(s.source(),s.target())) return true;
    return false;
}

Matrix visibility(const RegionRows& rows, const Matrix& query, int method)
{
    if (query.rows() != 1 || query.cols() != 2 || !query.allFinite())
        throw std::invalid_argument("Expected a finite plane query point");
    const auto region = read_region(rows);
    if (method < 0 || method > 2) throw std::invalid_argument("Unknown visibility method");
    if (method == 2 && region.holes_begin() != region.holes_end())
        throw std::invalid_argument("simple_polygon visibility requires a region without holes");
    const Point p(query(0,0),query(0,1));
    if (region.outer_boundary().has_on_unbounded_side(p))
        throw std::invalid_argument("Query is outside the polygon");
    std::vector<Segment> boundary;
    const auto add = [&](const Ring& ring) {
        boundary.insert(boundary.end(),ring.edges_begin(),ring.edges_end());
    };
    add(region.outer_boundary());
    for (auto h = region.holes_begin(); h != region.holes_end(); ++h) {
        if (h->has_on_bounded_side(p)) throw std::invalid_argument("Query lies inside a hole");
        add(*h);
    }

    Arrangement env, output;
    CGAL::insert(env,boundary.begin(),boundary.end());
    const auto location = CGAL::Arr_naive_point_location<Arrangement>(env).locate(p);
    Face face;
    Edge side;
    if (const auto* interior = std::get_if<Face>(&location)) {
        if ((*interior)->is_unbounded()) throw std::invalid_argument("Query is outside the polygon face");
        face = *interior;
    } else if (const auto* edge = std::get_if<Edge>(&location)) {
        side = faces_region(*edge,boundary) ? *edge : (*edge)->twin();
        if (!faces_region(side,boundary)) throw std::runtime_error("Cannot locate polygon side of edge");
    } else {
        for (auto edge = env.halfedges_begin(); edge != env.halfedges_end(); ++edge) {
            if (edge->target()->point() != p || !faces_region(edge,boundary)) continue;
            if (side != Edge{}) throw std::invalid_argument("Boundary vertex has multiple incident interior sectors");
            side = edge;
        }
        if (side == Edge{}) throw std::runtime_error("Cannot locate polygon side of vertex");
    }

    // 三种策略共用域、查询定位和输出契约，只切换原生可见域算法。
    const auto compute = [&](const auto& algorithm) {
        if (side != Edge{}) return algorithm.compute_visibility(p,side,output);
        return algorithm.compute_visibility(p,face,output);
    };
    Arrangement::Face_handle visible;
    if (method == 1)
        visible = compute(CGAL::Rotational_sweep_visibility_2<Arrangement,CGAL::Tag_true>(env));
    else if (method == 2)
        visible = compute(CGAL::Simple_polygon_visibility_2<Arrangement,CGAL::Tag_true>(env));
    else
        visible = compute(CGAL::Triangular_expansion_visibility_2<Arrangement,CGAL::Tag_true>(env));

    if (visible == Arrangement::Face_handle{} || visible->is_unbounded() ||
        visible->number_of_outer_ccbs() != 1 || visible->number_of_inner_ccbs() != 0)
        throw std::runtime_error("Unexpected topology of regularized visibility result");
    Ring result;
    auto start = visible->outer_ccb(), edge = start;
    do { result.push_back(edge->source()->point()); } while (++edge != start);
    if (!result.is_simple() || result.orientation() == CGAL::COLLINEAR)
        throw std::runtime_error("Degenerate visibility result");
    if (result.is_clockwise_oriented()) result.reverse_orientation();
    const auto output_rows = write_ring(result);
    const auto rounded = read_ring(output_rows);
    if (!rounded.is_simple() || !rounded.is_counterclockwise_oriented())
        throw std::overflow_error("Visibility ring loses topology at float64 precision");
    return output_rows;
}
}

NB_MODULE(_planar_visibility,m)
{
    m.def("visibility",&visibility,"polygon"_a,"query"_a,"method"_a=0,nb::call_guard<nb::gil_scoped_release>());
}
