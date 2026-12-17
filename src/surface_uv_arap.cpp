// 调用 CGAL 原生 ARAP 自由边界参数化，不执行额外的 UV 回退。
#include "surface_uv_arap.h"
#include <CGAL/Surface_mesh_parameterization/ARAP_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/parameterize.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <cmath>
#include <iterator>
#include <stdexcept>

namespace surface_uv {
CGAL::Surface_mesh_parameterization::Error_code arap(
    compas::Mesh& mesh,compas::Mesh::Halfedge_index boundary,UVMap uv,double lambda,
    std::array<int,2> anchors,unsigned iterations,double tolerance)
{
    namespace SMP=CGAL::Surface_mesh_parameterization;
    std::vector<compas::Mesh::Halfedge_index> non_manifold;
    CGAL::Polygon_mesh_processing::non_manifold_vertices(mesh,std::back_inserter(non_manifold));
    if (!non_manifold.empty()) throw std::invalid_argument("ARAP disk contains a nonmanifold vertex");
    for (const auto h:mesh.edges()) {
        const auto edge=mesh.halfedge(h);
        const auto squared=CGAL::squared_distance(mesh.point(mesh.source(edge)),mesh.point(mesh.target(edge)));
        if (!(squared>0.) || !std::isfinite(squared))
            throw std::invalid_argument("ARAP requires representable positive squared edge lengths");
    }
    for (const auto face:mesh.faces()) {
        const auto edge=mesh.halfedge(face);
        const auto& a=mesh.point(mesh.source(edge));
        const auto& b=mesh.point(mesh.target(edge));
        const auto& c=mesh.point(mesh.target(mesh.next(edge)));
        const auto squared=CGAL::squared_area(a,b,c);
        if (!(squared>0.) || !std::isfinite(squared))
            throw std::invalid_argument("ARAP requires representable positive squared face areas");
    }
    using Param=SMP::ARAP_parameterizer_3<compas::Mesh>;
    if (anchors==std::array<int,2>{-1,-1} && iterations==50 && tolerance==1e-6)
        return SMP::parameterize(mesh,Param{lambda},boundary,uv);
    Param::Border_parameterizer border;
    if (anchors!=std::array<int,2>{-1,-1}) {
        const auto n=mesh.number_of_vertices();
        if (lambda!=0. || anchors[0]<0 || anchors[1]<0 || anchors[0]==anchors[1]
            || std::size_t(anchors[0])>=n || std::size_t(anchors[1])>=n)
            throw std::invalid_argument("ARAP anchors require lambda zero and two distinct vertex rows");
        border=Param::Border_parameterizer(compas::Mesh::Vertex_index(anchors[0]),compas::Mesh::Vertex_index(anchors[1]));
    }
    return SMP::parameterize(mesh,Param{border,Param::Solver_traits{},lambda,iterations,tolerance},boundary,uv);
}
}
