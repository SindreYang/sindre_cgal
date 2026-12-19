// 精确构造的原生网格/平面/长方体裁剪和切开。旧绑定不换默认路径。
#include "mesh_cut_checks.h"
#include <CGAL/Polygon_mesh_processing/clip.h>

namespace {
K::Plane_3 checked_plane(Vertices plane,bool reverse)
{
    if (plane.rows()!=1 || plane.cols()!=4 || !plane.allFinite() ||
        (plane.leftCols(3).array()==0.).all())
        throw std::invalid_argument("Expected a finite plane with a nonzero normal");
    const K::Plane_3 p(plane(0,0),plane(0,1),plane(0,2),plane(0,3));
    return reverse?p.opposite():p;
}

K::Iso_cuboid_3 checked_box(Vertices limits)
{
    if (limits.rows()!=2 || limits.cols()!=3 || !limits.allFinite() ||
        !(limits.row(0).array()<limits.row(1).array()).all())
        throw std::invalid_argument("Expected finite strictly ordered box corners");
    return {Point(limits(0,0),limits(0,1),limits(0,2)),Point(limits(1,0),limits(1,1),limits(1,2))};
}

void check_controls(bool split,bool cap,bool keep_coplanar,bool read_only,bool self_intersection)
{
    if ((split && (cap || !keep_coplanar)) ||
        (cap && (read_only || self_intersection || !keep_coplanar)) ||
        (self_intersection && !read_only))
        throw std::invalid_argument("Incompatible cutting controls");
}

Result mesh_cut(Vertices va,Faces fa,Vertices vb,Faces fb,bool split,bool cap,bool keep_coplanar,
                bool read_only,bool self_intersection)
{
    check_controls(split,cap,keep_coplanar,read_only,self_intersection);
    auto a=CutMesh::from_triangles(va,fa,self_intersection);
    auto b=CutMesh::from_triangles(vb,fb);
    if (b.number_of_faces()==0) throw std::invalid_argument("A clipper cannot be empty");
    if (!split) CutMesh::require_volume(b);
    if (!a.is_empty()) {
        if (cap) CutMesh::require_volume(a);
        if (split)
            PMP::split(a,b,params::throw_on_self_intersection(!self_intersection),params::do_not_modify(read_only));
        else if (!PMP::clip(a,b,params::clip_volume(cap).use_compact_clipper(keep_coplanar)
                                       .throw_on_self_intersection(!self_intersection),params::do_not_modify(read_only)))
            throw std::runtime_error("CGAL could not produce a manifold mesh-clipping result");
    }
    return CutMesh::pack(a,cap);
}

bool all_surface_vertices_inside(const Mesh& mesh,const K::Iso_cuboid_3& box)
{
    for (auto v:mesh.vertices())
        if (!mesh.is_isolated(v) && box.has_on_unbounded_side(mesh.point(v))) return false;
    return true;
}

bool is_on_box_facet(const Mesh& mesh,Mesh::Face_index f,const K::Iso_cuboid_3& box)
{
    const auto h=mesh.halfedge(f);
    const auto& a=mesh.point(mesh.source(h));
    const auto& b=mesh.point(mesh.target(h));
    const auto& c=mesh.point(mesh.target(mesh.next(h)));
    for (int axis=0;axis<3;++axis)
        if (a[axis]==b[axis] && a[axis]==c[axis] &&
            (a[axis]==box.min_coord(axis) || a[axis]==box.max_coord(axis))) return true;
    return false;
}

Result box_cut(Vertices vertices,Faces faces,Vertices bounds,bool split,bool cap,bool keep_coplanar)
{
    check_controls(split,cap,keep_coplanar,false,false);
    const auto box=checked_box(bounds);
    auto mesh=CutMesh::from_triangles(vertices,faces);
    if (!mesh.is_empty()) {
        if (cap) CutMesh::require_volume(mesh);
        // 长方体凸；表面顶点都在闭盒内时无需重新共细化。
        // 不用于体裁剪：朝内闭壳可能表示无界补集，仍需原生体求交。
        if (!split && !cap && all_surface_vertices_inside(mesh,box)) {
            if (keep_coplanar) return CutMesh::pack(mesh,false);
            std::size_t coplanar=0;
            for (auto f:mesh.faces()) coplanar+=is_on_box_facet(mesh,f,box);
            if (coplanar==0) return CutMesh::pack(mesh,false);
            if (coplanar==mesh.number_of_faces()) {
                Mesh empty;
                return CutMesh::pack(empty,false);
            }
        }
        if (split)
            PMP::split(mesh,box,params::throw_on_self_intersection(true));
        else if (!PMP::clip(mesh,box,params::clip_volume(cap).use_compact_clipper(keep_coplanar)
                                           .throw_on_self_intersection(true)))
            throw std::runtime_error("CGAL could not produce a manifold box-clipping result");
    }
    return CutMesh::pack(mesh,cap);
}

Result plane_cut(Vertices vertices,Faces faces,Vertices plane,bool reverse,bool split,bool cap,bool keep_coplanar,
                 bool self_intersection,bool convex,bool polygonal)
{
    check_controls(split,cap,keep_coplanar,self_intersection,self_intersection);
    if ((convex && (split || !cap || self_intersection)) || (split && self_intersection))
        throw std::invalid_argument("Convex clipping requires a closed cap; cutting does not accept self-intersections");
    const auto p=checked_plane(plane,reverse);
    auto mesh=CutMesh::from_triangles(vertices,faces,self_intersection);
    if (!mesh.is_empty()) {
        if (cap) CutMesh::require_volume(mesh);
        if (convex) CutMesh::require_supporting_planes(mesh);
        if (split)
            PMP::split(mesh,p,params::do_not_triangulate_faces(polygonal).throw_on_self_intersection(true));
        else if (!PMP::clip(mesh,p,params::clip_volume(cap).use_compact_clipper(keep_coplanar)
             .allow_self_intersections(self_intersection).throw_on_self_intersection(!self_intersection)
             .use_convex_specialization(convex).do_not_triangulate_faces(polygonal)))
            throw std::runtime_error("CGAL could not produce a manifold plane-clipping result");
    }
    return CutMesh::pack(mesh,cap);
}
} // namespace

NB_MODULE(_mesh_surface_cut,m)
{
    m.def("mesh_cut",&mesh_cut);
    m.def("box_cut",&box_cut);
    m.def("plane_cut",&plane_cut);
}
