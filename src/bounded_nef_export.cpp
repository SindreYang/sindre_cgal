// 标准核 Nef 有界多壳与开放曲面的多边形导出、舍入复检。
#include "bounded_nef_native.h"
#include <CGAL/Polygon_mesh_processing/orient_polygon_soup.h>
#include <CGAL/boost/graph/convert_nef_polyhedron_to_polygon_mesh.h>

namespace bounded_nef_native {
namespace {
Eigen::RowVector3d round_point(const Point& p)
{
    return {CGAL::to_double(CGAL::exact(p.x())),CGAL::to_double(CGAL::exact(p.y())),CGAL::to_double(CGAL::exact(p.z()))};
}

}
Nef_mesh to_mesh(const Nef& nef_,bool triangulate)
{
    if (nef_.is_empty() || !bounded(nef_) || !valid_nef(nef_))
        throw std::invalid_argument("Expected a valid nonempty bounded Nef value for mesh export");
    for (auto v=nef_.vertices_begin();v!=nef_.vertices_end();++v)
        if (v->mark() && v->svertices_begin()==v->svertices_end() && !v->has_shalfloop())
            throw std::invalid_argument("A standalone Nef point cannot be exported as a polygon mesh");
    for (auto e=nef_.halfedges_begin();e!=nef_.halfedges_end();++e)
        if (e->mark() && e->is_isolated())
            throw std::invalid_argument("A standalone Nef edge cannot be exported as a polygon mesh");
    std::vector<Point> p;
    std::vector<std::vector<std::size_t>> f;
    CGAL::convert_nef_polyhedron_to_polygon_soup(nef_,p,f,triangulate);
    if (f.empty() || !PMP::is_polygon_soup_a_polygon_mesh(f))
        throw std::invalid_argument("CGAL result cannot be represented as an oriented polygon mesh");
    ExactMesh mesh;
    PMP::polygon_soup_to_polygon_mesh(p,f,mesh);
    if (mesh.number_of_faces()!=f.size()) throw std::runtime_error("CGAL conversion lost polygon faces");
    return nef_geometry::to_rows(mesh,round_point);
}

}
