// CGAL Seam_mesh：沿已有边切开网格并物化成保留来源的三角数组。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/boost/graph/Seam_mesh.h>
#include <CGAL/boost/graph/border.h>
#include <algorithm>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using Matrix=compas::RowMatrixXd;
using Indices=compas::RowMatrixXi;
using Vector=Eigen::VectorXi;
using Edge=Mesh::Edge_index;
using Vertex=Mesh::Vertex_index;
using Halfedge=Mesh::Halfedge_index;
using MeshFace=Mesh::Face_index;
using EMap=Mesh::Property_map<Edge,bool>;
using VMap=Mesh::Property_map<Vertex,bool>;
using Seam=CGAL::Seam_mesh<Mesh,EMap,VMap>;
using SeamHalfedge=Seam::halfedge_descriptor;
using SeamVertex=Seam::vertex_descriptor;
constexpr int limit=(std::numeric_limits<int>::max)();

std::size_t border_size(const Mesh& m)
{
    std::size_t count=0;
    for (const auto h:m.halfedges()) if (m.is_border(h)) ++count;
    return count;
}

void require_manifold(const Mesh& m)
{
    std::vector<Halfedge> nonmanifold;
    CGAL::Polygon_mesh_processing::non_manifold_vertices(m,std::back_inserter(nonmanifold));
    if (!nonmanifold.empty()) throw std::invalid_argument("Seam cuts require a manifold mesh without pinched vertices");
}

std::tuple<Matrix,Indices,Vector,Indices> cut(VRef vertices,FRef faces,FRef seams)
{
    if (faces.rows()>limit/6 || seams.cols()!=2 || seams.rows()>limit/2
        || vertices.rows()>limit-2*seams.rows())
        throw std::invalid_argument("Invalid seam shape or mesh exceeds index capacity");
    if (seams.size() && (seams.minCoeff()<0 || seams.maxCoeff()>=vertices.rows()))
        throw std::invalid_argument("Seam vertex index out of range");
    auto mesh=mesh_query::make_query_mesh(vertices,faces);
    require_manifold(mesh);
    const auto nborder=border_size(mesh);
    auto edges=mesh.add_property_map<Edge,bool>("e:cut_seam",false).first;
    auto verts=mesh.add_property_map<Vertex,bool>("v:cut_seam",false).first;
    Seam cut_mesh(mesh,edges,verts);
    std::vector<Halfedge> cut_edges;
    cut_edges.reserve(seams.rows());
    for (Eigen::Index i=0;i<seams.rows();++i) {
        const Vertex a(seams(i,0)), b(seams(i,1));
        if (a==b) throw std::invalid_argument("Seam endpoints must form a distinct mesh edge");
        const auto h=mesh.halfedge(a,b);
        if (h==Mesh::null_halfedge() || !cut_mesh.add_seam(a,b))
            throw std::invalid_argument("Seam edges must be existing, unique interior edges");
        cut_edges.push_back(h);
    }

    std::vector<int> originals;
    originals.reserve(vertices.rows()+2*seams.rows());
    for (Eigen::Index i=0;i<vertices.rows();++i) originals.push_back(static_cast<int>(i));
    std::vector<bool> assigned(vertices.rows(),false);
    std::map<SeamVertex,int> ids;
    Indices out_faces(faces.rows(),3);
    // 首次出现的每个源顶点保持原行号，其余扇区按原面／面角顺序追加。
    for (Eigen::Index i=0;i<faces.rows();++i) {
        auto h=mesh.halfedge(MeshFace(static_cast<MeshFace::size_type>(i)));
        for (int s=0;s<3 && mesh.target(h).idx()!=static_cast<unsigned int>(faces(i,0));++s)
            h=mesh.next(h);
        for (int j=0;j<3;++j) {
            const auto from=static_cast<int>(mesh.target(h).idx());
            if (from!=faces(i,j)) throw std::runtime_error("CGAL changed original face ordering");
            const auto v=cut_mesh.target(SeamHalfedge(h,false));
            if (mesh.target(v.hd.tmhd).idx()!=static_cast<unsigned int>(from))
                throw std::runtime_error("Unexpected CGAL seam vertex source");
            auto found=ids.find(v);
            if (found==ids.end()) {
                int row=from;
                if (assigned[from]) {
                    row=static_cast<int>(originals.size());
                    originals.push_back(from);
                }
                assigned[from]=true;
                found=ids.emplace(v,row).first;
            }
            out_faces(i,j)=found->second;
            h=mesh.next(h);
        }
    }

    Matrix out_vertices(originals.size(),3);
    Vector source(originals.size());
    for (std::size_t i=0;i<originals.size();++i) {
        const int original=originals[i];
        out_vertices.row(i)=vertices.row(original);
        source(i)=original;
    }

    Indices sides(cut_edges.size(),4);
    const auto target=[&](Halfedge side){return ids.at(cut_mesh.target(SeamHalfedge(side,false)));};
    const auto from=[&](Halfedge side){return target(mesh.prev(side));};
    for (std::size_t i=0;i<cut_edges.size();++i) {
        const auto h=cut_edges[i], opp=mesh.opposite(h);
        sides.row(i)<<from(h),target(h),target(opp),from(opp);
        if (sides(i,0)==sides(i,2) && sides(i,1)==sides(i,3))
            throw std::invalid_argument("A seam slit creates parallel edges that triangle index arrays cannot represent");
    }
    // 数组必须真的保留切缝；不允许重新导入时两侧又合并。
    auto realized=mesh_query::make_query_mesh(out_vertices,out_faces);
    require_manifold(realized);
    if (border_size(realized)!=nborder+2*cut_edges.size())
        throw std::runtime_error("CGAL seam cannot be materialized without changing its boundary");
    for (Eigen::Index i=0;i<sides.rows();++i) for (int j=0;j<2;++j) {
        const auto h=realized.halfedge(Vertex(sides(i,2*j)),Vertex(sides(i,2*j+1)));
        if (h==Mesh::null_halfedge() || (!realized.is_border(h) && !realized.is_border(realized.opposite(h))))
            throw std::runtime_error("A materialized seam side is not on the boundary");
    }
    return {std::move(out_vertices),std::move(out_faces),std::move(source),std::move(sides)};
}
}

NB_MODULE(_mesh_seams,m)
{
    m.def("cut",&cut,"vertices"_a,"faces"_a,"seam_edges"_a,nb::call_guard<nb::gil_scoped_release>());
}
