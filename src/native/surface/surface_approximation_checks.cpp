// 按原面行保留 VSA 的输入与输出拓扑证据，分别校验独立壳和开放曲面。
#include "surface_approximation_contract.h"
#include <CGAL/boost/graph/border.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <algorithm>
#include <iterator>
#include <limits>

namespace surface_approximation {
namespace {
namespace PMP=CGAL::Polygon_mesh_processing;
using Face=Mesh::Face_index;
using H=Mesh::Halfedge_index;

Topology validate_mesh(Mesh& mesh,bool allow_disconnected,std::vector<bool>& reversed)
{
    for (auto v:mesh.vertices())
        if (mesh.is_isolated(v))
            throw std::invalid_argument("Variational approximation requires no isolated vertices");
    if (!CGAL::is_valid_polygon_mesh(mesh))
        throw std::invalid_argument("Variational approximation requires a valid triangle mesh");
    std::vector<H> umbrellas;
    PMP::non_manifold_vertices(mesh,std::back_inserter(umbrellas));
    if (!umbrellas.empty())
        throw std::invalid_argument("Variational approximation requires manifold vertices");
    auto components=mesh.add_property_map<Face,std::size_t>("f:vsa_component",0).first;
    const auto count=PMP::connected_components(mesh,components);
    if (!allow_disconnected && count!=1)
        throw std::invalid_argument("Variational approximation requires one face-connected component");
    if (PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Variational approximation requires a surface without intersections");

    Topology topology;
    topology.component_loops.assign(count,0);
    topology.face_components.resize(mesh.number_of_faces());
    std::vector<std::ptrdiff_t> euler(count,0);
    for (auto face:mesh.faces()) {
        const auto cc=components[face];
        topology.face_components[face.idx()]=cc;
        ++euler[cc];
    }
    const auto component_of=[&](H h) {
        if (mesh.is_border(h)) h=mesh.opposite(h);
        return components[mesh.face(h)];
    };
    for (auto e:mesh.edges()) --euler[component_of(mesh.halfedge(e))];
    for (auto v:mesh.vertices()) ++euler[component_of(mesh.halfedge(v))];
    std::vector<H> boundary_rings;
    CGAL::extract_boundary_cycles(mesh,std::back_inserter(boundary_rings));
    topology.boundary_loops=boundary_rings.size();
    for (auto h:boundary_rings) ++topology.component_loops[component_of(h)];
    for (std::size_t i=0;i<count;++i) topology.signature.emplace_back(topology.component_loops[i],euler[i]);
    std::sort(topology.signature.begin(),topology.signature.end());

    reversed.assign(count,false);
    if (count==1) {
        reversed[0]=topology.boundary_loops==0 && !PMP::is_outward_oriented(mesh);
    } else if (std::find(topology.component_loops.begin(),topology.component_loops.end(),0)!=topology.component_loops.end()) {
        std::vector<Mesh> pieces;
        PMP::split_connected_components(mesh,pieces,CGAL::parameters::face_patch_map(components));
        if (pieces.size()!=count) throw std::runtime_error("CGAL returned inconsistent VSA component information");
        for (std::size_t i=0;i<count;++i)
            if (topology.component_loops[i]==0) reversed[i]=!PMP::is_outward_oriented(pieces[i]);
    }
    mesh.remove_property_map(components);
    return topology;
}
}

Mesh validate_input(VRef v,FRef f,Topology& topology,bool allow_disconnected)
{
    if (f.rows()==0 || f.rows()>(std::numeric_limits<int>::max)()/3)
        throw std::invalid_argument("Variational approximation requires a nonempty surface within int32 bounds");
    auto mesh=mesh_query::make_query_mesh(v,f);
    std::vector<bool> reversed;
    topology=validate_mesh(mesh,allow_disconnected,reversed);
    if (std::any_of(reversed.begin(),reversed.end(),[](bool flag){return flag;}))
        throw std::invalid_argument("Closed input surfaces must be outward oriented");
    return mesh;
}

Status validate_output(VRef v,Faces& f,const Topology& original)
{
    if (f.rows()==0 || v.rows()==0 || f.rows()>(std::numeric_limits<int>::max)()/3)
        return INVALID_OUTPUT;
    try {
        auto mesh=mesh_query::make_query_mesh(v,f);
        std::vector<bool> reversed;
        const auto topology=validate_mesh(mesh,original.signature.size()>1,reversed);
        if (!(topology==original))
            return DIFFERENT_TOPOLOGY;
        for (Eigen::Index i=0;i<f.rows();++i)
            if (reversed[topology.face_components[i]]) std::swap(f(i,0),f(i,1));
    } catch (const std::invalid_argument&) {
        return INVALID_OUTPUT;
    }
    return READY;
}
}
