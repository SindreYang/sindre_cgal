// SMDS_3 已有材料体网格的界面复形及奇异接合边。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/SMDS_3/tet_soup_to_c3t3.h>
#include <CGAL/Tetrahedral_remeshing/Remeshing_triangulation_3.h>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using Tri=CGAL::Tetrahedral_remeshing::Remeshing_triangulation_3<K>;
using Complex=CGAL::Mesh_complex_3_in_triangulation_3<Tri>;
using Matrix=compas::RowMatrixXi;
using Vertices=compas::RowMatrixXd;
using Labels=Eigen::VectorXi;
using Face=std::array<int,3>;
using Tet=std::array<int,4>;
using Edge=std::array<int,2>;
using Pair=std::array<int,2>;
using Result=std::tuple<Matrix,Matrix,Matrix,Matrix>;
constexpr int limit=(std::numeric_limits<int>::max)();

template<class A> A key(A a)
{
    std::sort(a.begin(),a.end());
    return a;
}

Result interfaces(const Vertices& vertices,const Matrix& input,const Labels& mat,int selected)
{
    if(vertices.cols()!=3 || vertices.rows()>=limit || !vertices.allFinite()
       || input.cols()!=4 || input.rows()>limit/12 || mat.size()!=input.rows()
       || (mat.array()<=0).any() || selected<0)
        throw std::invalid_argument("Expected finite vertices, tetrahedra and one positive material per cell");
    if(!input.rows()) return {Matrix(0,3),Matrix(0,2),Matrix(0,2),Matrix(0,2)};
    if(input.minCoeff()<0 || input.maxCoeff()>=vertices.rows())
        throw std::invalid_argument("Tetrahedron vertex index out of range");

    // 用使用中的顶点建立复形，保留从 CGAL 句柄回原行号的映射。
    std::vector<K::Point_3> points;
    std::vector<int> original, compact(vertices.rows(),-1);
    std::map<K::Point_3,int> point_ids;
    std::vector<Tet> cells;
    std::map<Tet,int> cell_ids;
    struct Side { CGAL::Orientation sign; int count; };
    std::map<Face,Side> sides;
    for(int row=0;row<input.rows();++row) {
        Tet t{};
        for(int s=0;s<4;++s) {
            const int v=input(row,s);
            if(compact[v]<0) {
                compact[v]=static_cast<int>(points.size());
                points.emplace_back(vertices(v,0),vertices(v,1),vertices(v,2));
                if(!point_ids.emplace(points.back(),v).second)
                    throw std::invalid_argument("Coincident used vertices require a common index");
                original.push_back(v);
            }
            t[s]=compact[v];
        }
        if(!cell_ids.emplace(key(t),row).second) throw std::invalid_argument("Duplicate tetrahedron");
        const auto orient=CGAL::orientation(points[t[0]],points[t[1]],points[t[2]],points[t[3]]);
        if(orient==CGAL::COPLANAR) throw std::invalid_argument("Degenerate tetrahedron");
        if(orient==CGAL::NEGATIVE) std::swap(t[0],t[1]);
        cells.push_back(t);
        for(int s=0;s<4;++s) {
            const Face f=key(Face{t[(s+1)%4],t[(s+2)%4],t[(s+3)%4]});
            const auto sign=CGAL::orientation(points[f[0]],points[f[1]],points[f[2]],points[t[s]]);
            const auto [it,inserted]=sides.emplace(f,Side{sign,1});
            if(!inserted) {
                if(it->second.count==2) throw std::invalid_argument("Nonmanifold tetrahedral face");
                if(it->second.sign==sign) throw std::invalid_argument("Adjacent tetrahedra lie on the same side");
                ++it->second.count;
            }
        }
    }
    std::map<Edge,int> boundary_edges;
    for(const auto& [f,side]:sides) if(side.count==1)
        for(int i=0;i<3;++i) ++boundary_edges[key(Edge{f[i],f[(i+1)%3]})];
    for(const auto& [e,n]:boundary_edges)
        if(n!=2) throw std::invalid_argument("Nonmanifold tetrahedral boundary edge");

    // 由 CGAL 装入材料域号和原单元连接，不做 Delaunay 重建。
    Complex complex;
    auto& tri=complex.triangulation();
    std::vector<Tri::Vertex_handle> vh;
    const std::vector<int> materials(mat.data(),mat.data()+mat.size());
    if(!CGAL::SMDS_3::build_triangulation_impl(tri,points,cells,materials,
        std::map<Face,int>{},vh,false,false,false))
        throw std::invalid_argument("CGAL could not import the tetrahedral complex");
    std::map<Tri::Vertex_handle,int> vertex_id;
    for(int i=0;i<static_cast<int>(original.size());++i) vertex_id.emplace(vh[i+1],i);
    std::map<Tri::Cell_handle,int> cell_id;
    for(const auto c:tri.finite_cell_handles()) {
        Tet t{};
        for(int i=0;i<4;++i) t[i]=vertex_id.at(c->vertex(i));
        cell_id.emplace(c,cell_ids.at(key(t)));
    }
    complex.rescan_after_load_of_triangulation();
    const auto& structure=complex.triangulation();
    // 用材料对作为稳定的 surface patch 标签映射；同材料共有面不是曲面。
    std::map<Pair,int> patch_ids;
    for(auto f:structure.finite_facets()) {
        const int a=complex.subdomain_index(f.first), b=complex.subdomain_index(f.first->neighbor(f.second));
        if(a==b || (selected && a!=selected && b!=selected)) continue;
        const int patch=patch_ids.emplace(key(Pair{a,b}),static_cast<int>(patch_ids.size())+1).first->second;
        complex.add_to_complex(f,patch);
    }

    struct Record { Face f; Pair owner, material; };
    std::map<Face,Record> records;
    std::map<Edge,Tri::Edge> edge_handles;
    for(const auto& f:complex.facets_in_complex()) {
        auto inside=f;
        auto outside=structure.mirror_facet(f);
        int a=complex.subdomain_index(inside.first), b=complex.subdomain_index(outside.first);
        if(a==0 || (b!=0 && (selected ? a!=selected : a>b))) {
            std::swap(a,b);
            std::swap(inside,outside);
        }
        const auto c=inside.first;
        const int s=inside.second;
        std::array<int,3> slots{(s+1)%4,(s+2)%4,(s+3)%4};
        Face local{};
        for(int j=0;j<3;++j) local[j]=vertex_id.at(c->vertex(slots[j]));
        if(CGAL::orientation(points[local[0]],points[local[1]],points[local[2]],
                             points[vertex_id.at(c->vertex(s))])==CGAL::POSITIVE)
            std::swap(local[0],local[1]);
        Face face{original[local[0]],original[local[1]],original[local[2]]};
        std::rotate(face.begin(),std::min_element(face.begin(),face.end()),face.end());
        records.emplace(key(face),Record{face,{cell_id.at(c),b ? cell_id.at(outside.first) : -1},{a,b}});
        for(int j=0;j<3;++j) {
            const int i0=slots[j],i1=slots[(j+1)%3];
            edge_handles.emplace(key(Edge{original[vertex_id.at(c->vertex(i0))],
                                          original[vertex_id.at(c->vertex(i1))]}),Tri::Edge(c,i0,i1));
        }
    }
    if(records.size()!=complex.number_of_facets_in_complex()) throw std::runtime_error("Inconsistent material interface count");
    std::vector<Edge> singular;
    for(const auto& [e,h]:edge_handles) if(complex.face_status(h)==Complex::SINGULAR) singular.push_back(e);
    Matrix facets(records.size(),3), owners(records.size(),2), labels(records.size(),2), junctions(singular.size(),2);
    Eigen::Index r=0;
    for(const auto& [k,entry]:records) {
        for(int i=0;i<3;++i) facets(r,i)=entry.f[i];
        for(int i=0;i<2;++i) { owners(r,i)=entry.owner[i]; labels(r,i)=entry.material[i]; }
        ++r;
    }
    for(Eigen::Index i=0;i<junctions.rows();++i)
        for(int j=0;j<2;++j) junctions(i,j)=singular[i][j];
    return {std::move(facets),std::move(owners),std::move(labels),std::move(junctions)};
}
}

NB_MODULE(_material_interfaces,m)
{
    m.def("interfaces",&interfaces,nb::call_guard<nb::gil_scoped_release>());
}
