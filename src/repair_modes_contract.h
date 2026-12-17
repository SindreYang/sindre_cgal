// PMP 修复用原始索引网格，不自动变换坐标、不跳过原始面。
#pragma once
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/boost/graph/helpers.h>
#include <array>
#include <algorithm>
#include <iterator>

namespace repair_mode {
using namespace mesh_query;
namespace PMP=CGAL::Polygon_mesh_processing;
using I=compas::RowMatrixXi;
using D=compas::RowMatrixXd;
using IDs=Eigen::VectorXi;
using V=Mesh::Vertex_index;
using F=Mesh::Face_index;
using E=Mesh::Edge_index;
using H=Mesh::Halfedge_index;
using Point=compas::Point;
constexpr auto index_max=(std::numeric_limits<int>::max)();

inline Mesh surface(VRef v,FRef f,bool allow_degenerate=false)
{
    if (f.rows()>index_max/3) throw std::invalid_argument("Triangle mesh exceeds index capacity");
    if (!allow_degenerate) return make_query_mesh(v,f);
    if (v.cols()!=3 || f.cols()!=3 || v.rows()>index_max || !v.allFinite())
        throw std::invalid_argument("Expected finite vertices and integer triangle faces");
    for (Eigen::Index i=0;i<f.rows();++i) {
        if ((f.row(i).array()<0).any() || (f.row(i).array()>=v.rows()).any())
            throw std::invalid_argument("Face index out of bounds");
        if (f(i,0)==f(i,1) || f(i,0)==f(i,2) || f(i,1)==f(i,2))
            throw std::invalid_argument("Triangle connectivity requires distinct indices");
    }
    Mesh m=compas::mesh_from_vertices_and_faces(v,f);
    if (m.number_of_faces()!=static_cast<std::size_t>(f.rows()))
        throw std::invalid_argument("Invalid oriented mesh: face insertion rejected");
    return m;
}

inline void require_manifold(const Mesh& m)
{
    std::vector<H> invalid;
    PMP::non_manifold_vertices(m,std::back_inserter(invalid));
    if (!invalid.empty()) throw std::invalid_argument("Expected a manifold vertex fan");
}

inline H halfedge(const Mesh& m,int a,int b)
{
    if (a<0 || b<0 || a==b || std::size_t(a)>=m.number_of_vertices() || std::size_t(b)>=m.number_of_vertices())
        throw std::invalid_argument("Invalid edge endpoints");
    auto h=m.halfedge(V(a),V(b));
    if (h==Mesh::null_halfedge()) throw std::invalid_argument("Edge not in input mesh");
    return h;
}

inline std::tuple<D,I> compact_surface(Mesh& m)
{
    if (!CGAL::is_valid_polygon_mesh(m) || !CGAL::is_triangle_mesh(m))
        throw std::runtime_error("CGAL returned invalid polygon mesh topology");
    m.collect_garbage();
    return compas::mesh_to_vertices_and_faces(m);
}

inline I oriented_faces(const Mesh& m,FRef original)
{
    if (m.number_of_faces()!=static_cast<std::size_t>(original.rows()))
        throw std::runtime_error("Orientation changed original face cardinality");
    I f(original.rows(),3);
    for (auto face:m.faces()) {
        const auto h=m.halfedge(face);
        const std::array<int,3> row{static_cast<int>(m.source(h).idx()),static_cast<int>(m.target(h).idx()),
                                    static_cast<int>(m.target(m.next(h)).idx())};
        const auto start=std::find(row.begin(),row.end(),original(face.idx(),0));
        if (start==row.end()) throw std::runtime_error("Orientation changed original face incidence");
        for (int i=0;i<3;++i) f(face.idx(),i)=row[((start-row.begin())+i)%3];
        if (!((f(face.idx(),1)==original(face.idx(),1) && f(face.idx(),2)==original(face.idx(),2)) ||
              (f(face.idx(),1)==original(face.idx(),2) && f(face.idx(),2)==original(face.idx(),1))))
            throw std::runtime_error("Orientation returned an unexpected original vertex");
    }
    return f;
}
}
