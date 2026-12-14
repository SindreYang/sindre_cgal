// 封闭边界、孔洞和普通线约束分开标记；CGAL 自动精确拆分相交约束。
#include "cdt_domain.h"

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <cmath>
#include <map>
#include <unordered_map>

namespace {
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using VertexBase = CGAL::Triangulation_vertex_base_2<Kernel>;
using FaceInfo = CGAL::Triangulation_face_base_with_info_2<int, Kernel>;
using FaceBase = CGAL::Constrained_triangulation_face_base_2<Kernel, FaceInfo>;
using Tds = CGAL::Triangulation_data_structure_2<VertexBase, FaceBase>;
using CDT = CGAL::Constrained_Delaunay_triangulation_2<Kernel, Tds, CGAL::Exact_intersections_tag>;
using Tri = CGAL::Constrained_triangulation_plus_2<CDT>;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using Vertex = Tri::Vertex_handle;
using Face = Tri::Face_handle;


}

std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
pmp_constrained_delaunay_triangulation(
    Rows boundary_vertices, Rows internal_vertices,
    const std::vector<compas::RowMatrixXd>& holes,
    const std::vector<compas::RowMatrixXd>& curves,
    bool is_conforming, bool is_gabriel)
{
    Tri tr;
    const auto rings=cdt_domain::insert_constraints(tr,boundary_vertices,internal_vertices,holes,curves);

    if (is_gabriel)
        CGAL::make_conforming_Gabriel_2(tr);
    else if (is_conforming)
        CGAL::make_conforming_Delaunay_2(tr);
    cdt_domain::mark_domain(tr,rings);

    int n_faces=0;
    for (Face f : tr.finite_face_handles())
        if (f->info()==1) ++n_faces;
    if (n_faces==0)
        throw std::invalid_argument("No triangles remain in the bounded domain after applying holes");
    compas::RowMatrixXd vertices(tr.number_of_vertices(),3);
    compas::RowMatrixXi faces(n_faces,3);
    std::unordered_map<Vertex,int> indices;
    std::map<std::pair<double,double>,Vertex> seen;
    int i=0;
    for (Vertex v : tr.finite_vertex_handles()) {
        const auto& p=v->point();
        const double x=CGAL::to_double(p.x()), y=CGAL::to_double(p.y());
        if (!std::isfinite(x) || !std::isfinite(y) || !seen.emplace(std::make_pair(x,y),v).second)
            throw std::overflow_error("Distinct exact CDT vertices must stay distinct finite float64 coordinates");
        indices.emplace(v,i);
        vertices.row(i++) << x,y,0.0;
    }
    i=0;
    for (Face f : tr.finite_face_handles()) {
        if (f->info()!=1) continue;
        const int a=indices.at(f->vertex(0)), b=indices.at(f->vertex(1)), c=indices.at(f->vertex(2));
        cdt_domain::require_distinct_rounded_face(vertices,a,b,c);
        faces.row(i++) << a,b,c;
    }
    return {vertices,faces};
}
