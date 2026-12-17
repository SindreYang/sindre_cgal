// 用原生每顶点标量场细化，保留新顶点的等值及约束边。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/refine_mesh_at_isolevel.h>
#include <cmath>

namespace {
using namespace mesh_query;
using D=compas::RowMatrixXd;
using I=compas::RowMatrixXi;

auto refine(VRef v,FRef f,const Eigen::VectorXd& scalars,double level)
{
    if (scalars.size()!=v.rows() || !scalars.allFinite() || (scalars.cwiseAbs().array()>1e150).any() ||
        !std::isfinite(level) || std::abs(level)>1e150 || (v.cwiseAbs().array()>1e150).any())
        throw std::invalid_argument("Expected one representable finite scalar per vertex and a finite isovalue");
    auto mesh=make_query_mesh(v,f);
    auto val=mesh.add_property_map<Mesh::Vertex_index,double>("v:scalar",level).first;
    auto marked=mesh.add_property_map<Mesh::Edge_index,bool>("e:isoline",false).first;
    for (auto h:mesh.vertices()) put(val,h,scalars(h.idx()));
    CGAL::Polygon_mesh_processing::refine_mesh_at_isolevel(
        mesh,val,level,CGAL::parameters::edge_is_constrained_map(marked));
    if (mesh.number_of_vertices()>static_cast<std::size_t>((std::numeric_limits<int>::max)()) ||
        mesh.number_of_faces()>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::runtime_error("Mesh refinement exceeded int32");
    mesh.collect_garbage();
    auto [vertices,faces]=compas::mesh_to_vertices_and_faces(mesh);
    if (!vertices.allFinite()) throw std::runtime_error("Unrepresentable interpolated vertices");
    Eigen::VectorXd values(vertices.rows());
    for (auto h:mesh.vertices()) values(h.idx())=get(val,h);
    std::vector<std::pair<int,int>> edges;
    for (auto e:mesh.edges()) if (get(marked,e)) {
        const auto h=mesh.halfedge(e);
        edges.emplace_back(mesh.source(h).idx(),mesh.target(h).idx());
    }
    I constraints(edges.size(),2);
    for (std::size_t i=0;i<edges.size();++i) constraints.row(i)<<edges[i].first,edges[i].second;
    return std::make_tuple(std::move(vertices),std::move(faces),std::move(values),std::move(constraints));
}
} // namespace

NB_MODULE(_mesh_isovalue,m)
{
    m.def("refine",&refine);
}
