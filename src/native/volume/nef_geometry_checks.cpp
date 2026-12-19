// Nef 三维输入前置条件和舍入后的实际多边形闭合/几何复查。
#include "nef_geometry_contract.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Intersections_3/Segment_3_Segment_3.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/box_intersection_d.h>
#include <CGAL/boost/graph/helpers.h>
#include <array>
#include <algorithm>
#include <iterator>
#include <set>

namespace nef_geometry {
namespace {
namespace PMP=CGAL::Polygon_mesh_processing;
using Mesh=compas::Mesh;
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using P=K::Point_3;

void require_distinct(VRef v)
{
    std::set<std::array<double,3>> seen;
    for (Eigen::Index i=0;i<v.rows();++i)
        if (!seen.insert({v(i,0),v(i,1),v(i,2)}).second)
            throw std::invalid_argument("Nef vertices must be geometrically distinct");
}

void check_surface(const Mesh& mesh)
{
    if (!CGAL::is_valid_polygon_mesh(mesh)) throw std::invalid_argument("Expected valid polygon connectivity");
    for (auto node:mesh.vertices())
        if (mesh.is_isolated(node)) throw std::invalid_argument("Nef surface cannot silently omit isolated points");
    std::vector<Mesh::Halfedge_index> fans;
    PMP::non_manifold_vertices(mesh,std::back_inserter(fans));
    if (!fans.empty()) throw std::invalid_argument("Expected manifold vertex fans");
}
}

void validate_points(VRef v,std::size_t minimum)
{
    if (v.cols()!=3 || !v.allFinite() || std::size_t(v.rows())<minimum || v.rows()>(std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite Nef points with shape (N,3)");
}

Groups face_components(VRef v,FRef f,bool closed)
{
    validate_points(v,3);
    require_distinct(v);
    if (!f.rows() || f.rows()>(std::numeric_limits<int>::max)()/6)
        throw std::invalid_argument("Expected a nonempty Nef triangle surface within int32 capacity");
    auto mesh=mesh_query::make_query_mesh(v,f);
    check_surface(mesh);
    if (closed && !CGAL::is_closed(mesh)) throw std::invalid_argument("Nef solid mesh must be closed");
    if (PMP::does_self_intersect(mesh)) throw std::invalid_argument("Nef mesh must be free of geometric intersections");
    auto cc=mesh.add_property_map<Mesh::Face_index,std::size_t>("f:nef_component",0).first;
    Groups groups(PMP::connected_components(mesh,cc));
    std::vector<bool> open(groups.size(),false);
    for (auto face:mesh.faces()) {
        const auto id=cc[face];
        groups[id].push_back(static_cast<int>(face.idx()));
        for (auto h:CGAL::halfedges_around_face(mesh.halfedge(face),mesh))
            open[id]=open[id] || mesh.is_border(mesh.opposite(h));
    }
    if (!closed && std::find(open.begin(),open.end(),false)!=open.end())
        throw std::invalid_argument("The explicit open Nef surface mode requires each component to have a boundary");
    return groups;
}

void validate_polygon(VRef v,bool convex)
{
    validate_points(v,3);
    require_distinct(v);
    std::vector<P> p;
    p.reserve(v.rows());
    for (Eigen::Index i=0;i<v.rows();++i) p.emplace_back(v(i,0),v(i,1),v(i,2));
    auto j=p.begin()+2;
    while (j!=p.end() && CGAL::collinear(p[0],p[1],*j)) ++j;
    if (j==p.end()) throw std::invalid_argument("Nef polygon requires noncollinear points");
    const K::Plane_3 plane(p[0],p[1],*j);
    CGAL::Polygon_2<K> ring;
    for (const auto& point:p) {
        if (!plane.has_on(point)) throw std::invalid_argument("Nef polygon must be exactly coplanar");
        ring.push_back(plane.to_2d(point));
    }
    if (!ring.is_simple()) throw std::invalid_argument("Nef polygon boundary crosses or overlaps itself");
    if (convex && !ring.is_convex()) throw std::invalid_argument("Minkowski facet features must be convex");
}

void validate_polylines(VRef v,const Eigen::VectorXi& offsets)
{
    validate_points(v,2);
    require_distinct(v);
    if (offsets.size()<2 || offsets(0)!=0 || offsets(offsets.size()-1)!=v.rows())
        throw std::invalid_argument("Invalid Nef polyline offsets");
    using Segment=K::Segment_3;
    using Box=CGAL::Box_intersection_d::Box_with_info_d<double,3,std::size_t>;
    std::vector<Segment> segments;
    std::vector<int> source, target;
    for (Eigen::Index i=1;i<offsets.size();++i) {
        const int begin=offsets(i-1),end=offsets(i);
        if (begin<0 || end>v.rows() || end<=begin || end-begin<2)
            throw std::invalid_argument("Every Nef polyline needs at least one edge");
        const auto p=[&](int j) { return P(v(j,0),v(j,1),v(j,2)); };
        for (int k=begin+1;k<end;++k) {
            source.push_back(k-1); target.push_back(k); segments.emplace_back(p(k-1),p(k));
        }
    }
    std::vector<Box> boxes;
    for (std::size_t i=0;i<segments.size();++i) boxes.emplace_back(segments[i].bbox(),i);
    CGAL::box_self_intersection_d(boxes.begin(),boxes.end(),[&](const auto& one,const auto& two) {
        std::size_t i=one.info(),j=two.info();
        if (j<i) std::swap(i,j);
        const auto& a=segments[i];
        const auto& b=segments[j];
        if (target[i]==source[j]) {
            if (a.has_on(b.target()) || b.has_on(a.source()))
                throw std::invalid_argument("Nef polyline folds back over an adjacent edge");
        } else if (CGAL::do_intersect(a,b)) {
            throw std::invalid_argument("Nef polyline edges cross or touch away from adjacent endpoints");
        }
    });
}

void check_rounded_mesh(VRef v,const Rings& f)
{
    if (f.empty()) throw std::invalid_argument("Nef output cannot be expressed by polygonal faces");
    validate_points(v,3);
    require_distinct(v);
    auto mesh=compas::ngon_from_vertices_and_faces(v,f);
    if (mesh.number_of_faces()!=f.size()) throw std::runtime_error("Nef face connectivity was lost after rounding");
    check_surface(mesh);
    if (!CGAL::is_triangle_mesh(mesh) && !PMP::triangulate_faces(mesh))
        throw std::runtime_error("Rounded Nef mesh cannot be triangulated for verification");
    mesh.collect_garbage();
    auto [vertices,triangles]=compas::mesh_to_vertices_and_faces(mesh);
    auto check=mesh_query::make_query_mesh(vertices,triangles);
    if (PMP::does_self_intersect(check)) throw std::runtime_error("Rounded Nef mesh has intersecting faces");
}
}
