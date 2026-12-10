// 补孔前后核对原边界、补片缝合和完整三角面拓扑。
#include "mesh_hole_filling_contract.h"
#include <CGAL/boost/graph/border.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <algorithm>
#include <iterator>
#include <queue>
#include <set>
#include <stdexcept>

namespace hole_filling {
namespace {
namespace PMP=CGAL::Polygon_mesh_processing;

void check_manifold(const Mesh& mesh)
{
    for (auto v:mesh.vertices())
        if (mesh.halfedge(v)==Mesh::null_halfedge())
            throw std::invalid_argument("Hole filling requires no isolated vertices");
    std::vector<Mesh::Halfedge_index> umbrellas;
    PMP::non_manifold_vertices(mesh,std::back_inserter(umbrellas));
    if (!umbrellas.empty())
        throw std::invalid_argument("Hole filling requires manifold boundary vertices");
}
}

Mesh checked_input(VRef v,FRef f,bool check_geometry)
{
    if (f.rows()==0)
        throw std::invalid_argument("Expected a nonempty orientable triangle mesh");
    auto mesh=mesh_query::make_query_mesh(v,f);
    check_manifold(mesh);
    if (check_geometry && PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Input mesh must not self-intersect");
    return mesh;
}

std::vector<LoopEntry> loops(const Mesh& mesh)
{
    std::vector<Mesh::Halfedge_index> starts;
    CGAL::extract_boundary_cycles(mesh,std::back_inserter(starts));
    std::vector<LoopEntry> result;
    for (const auto start:starts) {
        auto h=start;
        Loop ring;
        do {
            if (!CGAL::is_border(h,mesh))
                throw std::runtime_error("A mesh boundary loop contains a non-boundary halfedge");
            ring.push_back(static_cast<int>(mesh.source(h).idx()));
            h=mesh.next(h);
            if (ring.size()>mesh.number_of_halfedges())
                throw std::runtime_error("A mesh boundary cycle did not close");
        } while (h!=start);
        const std::set<int> unique(ring.begin(),ring.end());
        if (unique.size()!=ring.size() || ring.size()<3)
            throw std::invalid_argument("Boundary cycles must be simple loops of at least three vertices");
        std::rotate(ring.begin(),std::min_element(ring.begin(),ring.end()),ring.end());
        result.emplace_back(std::move(ring),start);
    }
    std::sort(result.begin(),result.end(),[](const auto& a,const auto& b){return a.first<b.first;});
    return result;
}

Tri face_rows(const Mesh& mesh,Mesh::Face_index face)
{
    const auto h=mesh.halfedge(face), n=mesh.next(h);
    if (mesh.next(mesh.next(n))!=h)
        throw std::runtime_error("Expected a triangular result face");
    return {static_cast<int>(mesh.source(h).idx()),static_cast<int>(mesh.target(h).idx()),
            static_cast<int>(mesh.target(n).idx())};
}

void validate_patch(const Mesh& mesh,int old_vertices,int old_faces,const Loop& boundary)
{
    using Edge=std::pair<int,int>;
    const auto key=[](int a,int b) -> Edge {return {(std::min)(a,b),(std::max)(a,b)};};
    std::set<Edge> expected, interface_edges, patch_edges;
    for (std::size_t i=0;i<boundary.size();++i)
        expected.insert(key(boundary[i],boundary[(i+1)%boundary.size()]));
    const std::set<int> boundary_vertices(boundary.begin(),boundary.end());
    std::set<int> patch_vertices;
    const int final_f=static_cast<int>(mesh.number_of_faces());
    std::vector<std::vector<int>> adjacency(final_f-old_faces);
    for (auto f:mesh.faces()) {
        const int fi=static_cast<int>(f.idx());
        if (fi<old_faces) continue;
        if (fi>=final_f)
            throw std::runtime_error("Patch face indices are not contiguous");
        const auto h0=mesh.halfedge(f);
        auto h=h0;
        do {
            const int a=static_cast<int>(mesh.source(h).idx()), b=static_cast<int>(mesh.target(h).idx());
            if (a<old_vertices && !boundary_vertices.contains(a))
                throw std::runtime_error("Patch touches an original vertex outside the selected loop");
            patch_vertices.insert(a);
            const auto edge=key(a,b);
            patch_edges.insert(edge);
            const auto nb=mesh.face(mesh.opposite(h));
            if (nb==Mesh::null_face())
                throw std::runtime_error("Patch did not close its selected boundary");
            if (nb.idx()<static_cast<std::size_t>(old_faces))
                interface_edges.insert(edge);
            else {
                if (nb.idx()>=static_cast<std::size_t>(final_f))
                    throw std::runtime_error("Patch neighbour index is not contiguous");
                adjacency[fi-old_faces].push_back(static_cast<int>(nb.idx())-old_faces);
            }
            h=mesh.next(h);
        } while (h!=h0);
    }
    if (interface_edges!=expected)
        throw std::runtime_error("Patch-to-original seam differs from the selected loop");
    if (static_cast<std::ptrdiff_t>(patch_vertices.size())-static_cast<std::ptrdiff_t>(patch_edges.size())
        +static_cast<std::ptrdiff_t>(adjacency.size())!=1
        || patch_vertices.size()!=boundary.size()+mesh.number_of_vertices()-old_vertices)
        throw std::runtime_error("Appended patch failed disk Euler or vertex ownership checks");
    std::vector<char> seen(adjacency.size(),0);
    std::queue<int> open;
    open.push(0);
    seen[0]=1;
    std::size_t reached=0;
    while (!open.empty()) {
        const auto i=open.front();open.pop();
        ++reached;
        for (const auto n:adjacency[i])
            if (!seen[n]) {seen[n]=1;open.push(n);}
    }
    if (reached!=adjacency.size())
        throw std::runtime_error("Appended patch is not face-connected");
}

void validate_output(VRef v,FRef f)
{
    try {
        auto mesh=mesh_query::make_query_mesh(v,f);
        check_manifold(mesh);
        if (PMP::does_self_intersect(mesh))
            throw std::invalid_argument("Patch intersects the original mesh or itself");
    } catch (const std::invalid_argument& e) {
        throw std::runtime_error(std::string("CGAL hole fill returned an invalid mesh: ")+e.what());
    }
}
}
