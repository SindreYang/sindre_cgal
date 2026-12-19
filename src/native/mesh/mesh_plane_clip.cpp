// 原生精确平面半空间裁剪，可选封闭实体截口。
#include "checked_mesh_query.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/clip.h>
#include <CGAL/Polygon_mesh_processing/refine_with_plane.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>

namespace {
namespace PMP=CGAL::Polygon_mesh_processing;
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using ExactMesh=CGAL::Surface_mesh<K::Point_3>;
using Matrix=compas::RowMatrixXd;
using Indices=compas::RowMatrixXi;

ExactMesh make_exact_mesh(const Matrix& v,const Indices& f)
{
    const auto topology=mesh_query::make_query_mesh(v,f);
    ExactMesh mesh;
    std::vector<ExactMesh::Vertex_index> ids;
    ids.reserve(v.rows());
    for (Eigen::Index i=0;i<v.rows();++i)
        ids.push_back(mesh.add_vertex(K::Point_3(v(i,0),v(i,1),v(i,2))));
    for (auto ff:topology.faces()) {
        std::vector<ExactMesh::Vertex_index> face;
        for (auto vi:CGAL::vertices_around_face(topology.halfedge(ff),topology)) face.push_back(ids.at(vi.idx()));
        if (mesh.add_face(face)==ExactMesh::null_face())
            throw std::runtime_error("Cannot recreate exact input mesh topology");
    }
    PMP::remove_isolated_vertices(mesh);
    return mesh;
}

std::tuple<Matrix,Indices> clip(const Matrix& v,const Indices& f,const Matrix& plane,bool cap,bool positive,bool keep_coplanar)
{
    if (plane.rows()!=1 || plane.cols()!=4 || !plane.allFinite() || plane.leftCols(3).isZero(0))
        throw std::invalid_argument("Expected a finite plane with a nonzero normal");
    if (cap && !keep_coplanar)
        throw std::invalid_argument("keep_coplanar=False requires cap=False");
    if (f.rows()==0) {
        (void)mesh_query::make_query_mesh(v,f);
        return {Matrix(0,3),Indices(0,3)};
    }
    auto mesh=make_exact_mesh(v,f);
    if (PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Plane clipping requires a mesh without self-intersections");
    if (cap && (!CGAL::is_closed(mesh) || !PMP::does_bound_a_volume(mesh)))
        throw std::invalid_argument("Capped clipping requires a closed mesh bounding a volume");
    const K::Plane_3 p0(plane(0,0),plane(0,1),plane(0,2),plane(0,3));
    const auto p=positive?p0.opposite():p0;
    if (!PMP::clip(mesh,p,CGAL::parameters::clip_volume(cap).throw_on_self_intersection(true)
                                   .use_compact_clipper(keep_coplanar)))
        throw std::runtime_error("CGAL plane clipping did not produce a manifold result");
    if (mesh.number_of_faces()==0) return {Matrix(0,3),Indices(0,3)};
    PMP::remove_isolated_vertices(mesh);
    mesh.collect_garbage();
    if (!CGAL::is_triangle_mesh(mesh) || (cap && !CGAL::is_closed(mesh)))
        throw std::runtime_error("Unexpected topology after plane clipping");
    if (mesh.number_of_vertices()>static_cast<std::size_t>((std::numeric_limits<int>::max)()) ||
        mesh.number_of_faces()>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::overflow_error("Clipped mesh exceeds int32 capacity");

    Matrix out_v(mesh.number_of_vertices(),3);
    Indices out_f(mesh.number_of_faces(),3);
    for (auto vv:mesh.vertices()) {
        const auto pt=mesh.point(vv);
        if (p.has_on_positive_side(pt)) throw std::runtime_error("A clipped vertex is outside the retained side");
        out_v.row(vv.idx())<<CGAL::to_double(pt.x()),CGAL::to_double(pt.y()),CGAL::to_double(pt.z());
    }
    for (auto ff:mesh.faces()) {
        int i=0;
        for (auto vv:CGAL::vertices_around_face(mesh.halfedge(ff),mesh)) out_f(ff.idx(),i++)=static_cast<int>(vv.idx());
    }
    const auto rounded=mesh_query::make_query_mesh(out_v,out_f);
    if (PMP::does_self_intersect(rounded) || (cap && !CGAL::is_closed(rounded)))
        throw std::runtime_error("Plane clip loses mesh validity after float64 conversion");
    return {std::move(out_v),std::move(out_f)};
}
std::tuple<Matrix,Indices> refine(const Matrix& v,const Indices& f,const Matrix& plane)
{
    if (plane.rows()!=1 || plane.cols()!=4 || !plane.allFinite() || plane.leftCols(3).isZero(0))
        throw std::invalid_argument("Expected a finite plane with a nonzero normal");
    auto mesh=make_exact_mesh(v,f);
    if (mesh.number_of_faces()==0) return {Matrix(0,3),Indices(0,3)};
    std::vector<ExactMesh::Halfedge_index> nonmanifold;
    PMP::non_manifold_vertices(mesh,std::back_inserter(nonmanifold));
    if (!nonmanifold.empty() || PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Plane refinement requires a manifold mesh without self-intersections");
    const bool closed=CGAL::is_closed(mesh);
    const K::Plane_3 p(plane(0,0),plane(0,1),plane(0,2),plane(0,3));
    PMP::refine_with_plane(mesh,p,CGAL::parameters::do_not_triangulate_faces(false));

    mesh.collect_garbage();
    if (!CGAL::is_triangle_mesh(mesh) || closed!=CGAL::is_closed(mesh) ||
        mesh.number_of_faces()<static_cast<std::size_t>(f.rows()))
        throw std::runtime_error("Unexpected topology after plane refinement");
    const auto limit=static_cast<std::size_t>((std::numeric_limits<int>::max)());
    if (mesh.number_of_vertices()>limit || mesh.number_of_faces()>limit)
        throw std::overflow_error("Refined mesh exceeds int32 capacity");

    Matrix out_v(mesh.number_of_vertices(),3);
    Indices out_f(mesh.number_of_faces(),3);
    for (auto vv:mesh.vertices()) {
        const auto pt=mesh.point(vv);
        out_v.row(vv.idx())<<CGAL::to_double(pt.x()),CGAL::to_double(pt.y()),CGAL::to_double(pt.z());
    }
    for (auto ff:mesh.faces()) {
        int i=0;
        bool positive=false,negative=false;
        for (auto vv:CGAL::vertices_around_face(mesh.halfedge(ff),mesh)) {
            const auto side=p.oriented_side(mesh.point(vv));
            positive|=side==CGAL::ON_POSITIVE_SIDE;
            negative|=side==CGAL::ON_NEGATIVE_SIDE;
            out_f(ff.idx(),i++)=static_cast<int>(vv.idx());
        }
        if (positive && negative)
            throw std::runtime_error("A refined face still crosses the plane");
    }
    try {
        const auto rounded=mesh_query::make_query_mesh(out_v,out_f);
        std::vector<mesh_query::Mesh::Halfedge_index> rounded_nonmanifold;
        PMP::non_manifold_vertices(rounded,std::back_inserter(rounded_nonmanifold));
        if (!rounded_nonmanifold.empty() || PMP::does_self_intersect(rounded) ||
            closed!=CGAL::is_closed(rounded))
            throw std::runtime_error("Plane refinement loses mesh validity after float64 conversion");
    } catch (const std::invalid_argument&) {
        throw std::runtime_error("Plane refinement loses mesh validity after float64 conversion");
    }
    return {std::move(out_v),std::move(out_f)};
}

}

NB_MODULE(_mesh_plane_clip,m)
{
    m.def("clip",&clip,"vertices"_a,"faces"_a,"plane"_a,"cap"_a,"positive"_a,"keep_coplanar"_a = true,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("refine",&refine,"vertices"_a,"faces"_a,"plane"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
