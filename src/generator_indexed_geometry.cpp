// 对 NumPy 索引几何直接调用 CGAL 原生按长度/面积生成器。
#include "point_generators_contract.h"
#include <CGAL/point_generators_3.h>
#include <CGAL/boost/graph/graph_traits_Surface_mesh.h>
#include <CGAL/boost/graph/properties_Surface_mesh.h>
#include <array>
#include <map>
#include <set>

namespace {
using namespace cgal_generator;
using P=K::Point_3;
using Face=std::array<int,3>;
using Tet=std::array<int,4>;

std::vector<P> points(A xyz)
{
    check_coordinates(xyz,3);
    std::vector<P> out;
    out.reserve(xyz.rows());
    for(Eigen::Index i=0;i<xyz.rows();++i) out.emplace_back(xyz(i,0),xyz(i,1),xyz(i,2));
    return out;
}

void check_cells(I cells,Eigen::Index n,int arity)
{
    if(cells.cols()!=arity || cells.rows()>1'000'000 || (cells.size() && (cells.minCoeff()<0 || cells.maxCoeff()>=n)))
        throw std::invalid_argument("Invalid geometry indices");
}

void check_triangle(const std::vector<P>& p,const Face& ids)
{
    const auto a=K::Triangle_3(p[ids[0]],p[ids[1]],p[ids[2]]).squared_area();
    if(!(a>0.) || !std::isfinite(a))
        throw std::invalid_argument("Degenerate or unrepresentable sampling triangle");
}

D triangle_soup(A xyz,I faces,int n,unsigned seed)
{
    check_count(n,3);
    check_cells(faces,xyz.rows(),3);
    if(n==0) return D(0,3);
    if(!faces.rows()) throw std::invalid_argument("No triangle to sample");
    const auto p=points(xyz);
    std::vector<Face> entries;
    entries.reserve(faces.rows());
    for(Eigen::Index i=0;i<faces.rows();++i) {
        const Face row{faces(i,0),faces(i,1),faces(i,2)};
        check_triangle(p,row);
        entries.push_back(row);
    }
    CGAL::Random rng(seed);
    return sample(CGAL::Random_points_in_triangle_soup_3<std::vector<P>,std::vector<Face>>(p,entries,rng),n,3);
}

D graph_edges(A xyz,I edges,int n,unsigned seed)
{
    check_count(n,3);
    check_cells(edges,xyz.rows(),2);
    if(n==0) return D(0,3);
    if(!edges.rows()) throw std::invalid_argument("No graph edge to sample");
    const auto p=points(xyz);
    CGAL::Surface_mesh<P> mesh;
    std::vector<decltype(mesh)::Vertex_index> v;
    v.reserve(p.size());
    for(const auto& q:p) v.push_back(mesh.add_vertex(q));
    for(Eigen::Index i=0;i<edges.rows();++i) {
        const int a=edges(i,0),b=edges(i,1);
        const auto length=K::Segment_3(p[a],p[b]).squared_length();
        if (!(length>0.) || !std::isfinite(length))
            throw std::invalid_argument("Degenerate or unrepresentable graph segment");
        mesh.add_edge(v[a],v[b]);
    }
    CGAL::Random rng(seed);
    return sample(CGAL::Random_points_on_graph_edges_3<decltype(mesh)>(mesh,rng),n,3);
}

// C3t3 的只读面/单元概念适配器。保留原始 tetra 顶点，不先重剖分。
struct Indexed_tetrahedra {
    struct Triangulation {
        using Point_3=P;
        using Bare_point=P;
        using Triangle=K::Triangle_3;
        using Cell_handle=std::size_t;
        using Facet=std::pair<Cell_handle,int>;
        using Geom_traits=K;
        std::vector<P> vertices;
        std::vector<Tet> cells;
        const P& point(Cell_handle cell,int local) const {return vertices[cells[cell][local]];}
        K geom_traits() const {return K();}
    };
    Triangulation tr;
    std::vector<Triangulation::Facet> boundary;
    const auto& triangulation() const {return tr;}
    auto facets_in_complex_begin() const {return boundary.cbegin();}
    auto facets_in_complex_end() const {return boundary.cend();}
};

D tet_boundary(A xyz,I tetra,int n,unsigned seed)
{
    check_count(n,3);
    check_cells(tetra,xyz.rows(),4);
    if(n==0) return D(0,3);
    if(!tetra.rows()) throw std::invalid_argument("No tetrahedral cell to sample");
    Indexed_tetrahedra complex;
    complex.tr.vertices=points(xyz);
    const auto& p=complex.tr.vertices;
    std::set<Tet> known;
    struct Incidence {std::size_t row;int local;CGAL::Orientation side;int count;};
    std::map<Face,Incidence> faces;
    for(Eigen::Index i=0;i<tetra.rows();++i) {
        const Tet t{tetra(i,0),tetra(i,1),tetra(i,2),tetra(i,3)};
        Tet key=t;
        std::sort(key.begin(),key.end());
        if (CGAL::orientation(p[t[0]],p[t[1]],p[t[2]],p[t[3]])==CGAL::COPLANAR || !known.insert(key).second)
            throw std::invalid_argument("Degenerate or repeated tetrahedral cell");
        complex.tr.cells.push_back(t);
        for(int j=0;j<4;++j) {
            Face f{t[(j+1)&3],t[(j+2)&3],t[(j+3)&3]};
            std::sort(f.begin(),f.end());
            const auto side=CGAL::orientation(p[f[0]],p[f[1]],p[f[2]],p[t[j]]);
            const auto [where,fresh]=faces.emplace(f,Incidence{static_cast<std::size_t>(i),j,side,1});
            if (!fresh) {
                if(where->second.count!=1 || side==where->second.side)
                    throw std::invalid_argument("Nonmanifold or overlapping shared tetrahedral face");
                where->second.count=2;
            }
        }
    }
    for(const auto& [tri,face]:faces) if(face.count==1) {
        check_triangle(p,tri);
        complex.boundary.emplace_back(face.row,face.local);
    }
    if(complex.boundary.empty()) throw std::invalid_argument("No finite exterior facet");
    CGAL::Random rng(seed);
    return sample(CGAL::Random_points_in_tetrahedral_mesh_boundary_3<Indexed_tetrahedra>(complex,rng),n,3);
}
} // namespace

NB_MODULE(_generator_indexed_geometry,m)
{
    m.def("triangle_soup",&triangle_soup);
    m.def("graph_edges",&graph_edges);
    m.def("tet_boundary",&tet_boundary);
}
