// 扩展核 Nef 的两种有界网格转换分开实例化，以免增加原生编译峰值。
#include "spatial_nef_native.h"
#include <CGAL/Polygon_mesh_processing/orient_polygon_soup.h>
#include <CGAL/boost/graph/convert_nef_polyhedron_to_polygon_mesh.h>
#include <CGAL/boost/graph/graph_traits_Polyhedron_3.h>

namespace spatial_nef_native {
namespace {
void reject_unrepresented_features(const Nef& n)
{
    for (auto v=n.vertices_begin();v!=n.vertices_end();++v)
        if (Nef::Infi_box::is_standard(v->point()) && v->mark()
            && v->svertices_begin()==v->svertices_end() && !v->has_shalfloop())
            throw std::invalid_argument("A standalone Nef point cannot be exported as a polygon mesh");
    for (auto e=n.halfedges_begin();e!=n.halfedges_end();++e)
        if (Nef::Infi_box::is_standard(e->source()->point()) && e->mark() && e->is_isolated())
            throw std::invalid_argument("A standalone Nef edge cannot be exported as a polygon mesh");
}

Eigen::RowVector3d rounded(const Point& input)
{
    if (!Nef::Infi_box::is_standard(input)) throw std::runtime_error("Unbounded Nef vertex cannot be rounded");
    const auto p=Nef::Infi_box::standard_point(input);
    const auto den=Q(p.hw());
    return {CGAL::to_double(Q(p.hx())/den),CGAL::to_double(Q(p.hy())/den),CGAL::to_double(Q(p.hz())/den)};
}

}
nef_geometry::Nef_mesh to_mesh(const Nef& nef_,bool triangulate,bool general)
{
    if (!bounded_selection(nef_) || nef_.is_empty() || !valid_nef(nef_))
        throw std::invalid_argument("Nef mesh conversion requires a nonempty, valid bounded point set");
    if (!general) {
        if (!nef_.is_simple() || nef_.number_of_volumes()!=3 || nef_!=nef_.regularization())
            throw std::invalid_argument("Simple Nef export requires one closed, simple three-dimensional shell");
        CGAL::Polyhedron_3<Kernel> polygon;
        nef_.convert_to_polyhedron(polygon);
        return nef_geometry::to_rows(polygon,rounded);
    }
    reject_unrepresented_features(nef_);
    PointRange vertices;
    std::vector<std::vector<std::size_t>> faces;
    CGAL::convert_nef_polyhedron_to_polygon_soup(nef_,vertices,faces,triangulate);
    if (faces.empty() || !CGAL::Polygon_mesh_processing::is_polygon_soup_a_polygon_mesh(faces))
        throw std::invalid_argument("CGAL Nef polygon faces cannot form an oriented mesh");
    CGAL::Surface_mesh<Point> mesh;
    CGAL::Polygon_mesh_processing::polygon_soup_to_polygon_mesh(vertices,faces,mesh);
    if (mesh.number_of_faces()!=faces.size()) throw std::runtime_error("CGAL Nef conversion lost polygon faces");
    return nef_geometry::to_rows(mesh,rounded);
}
}
