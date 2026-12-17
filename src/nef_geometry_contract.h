// 两个 CGAL Nef 核共用的数组语义和严格转换守卫，不混用集合表示。
#pragma once

#include "checked_mesh_query.h"
#include <CGAL/boost/graph/iterator.h>
#include <limits>
#include <map>
#include <tuple>
#include <vector>

namespace nef_geometry {
using mesh_query::VRef;
using mesh_query::FRef;
using D=compas::RowMatrixXd;
using Rings=std::vector<std::vector<int>>;
using Groups=std::vector<std::vector<int>>;
using Nef_mesh=std::tuple<D,Rings>;

Groups face_components(VRef v,FRef f,bool closed);
void validate_polygon(VRef v,bool convex);
void validate_polylines(VRef v,const Eigen::VectorXi& offsets);
void check_rounded_mesh(VRef v,const Rings& f);
void validate_points(VRef v,std::size_t minimum);

inline int checked_count(std::size_t n)
{
    if (n>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::overflow_error("Nef shape exceeds the int32 row range");
    return static_cast<int>(n);
}

template<class Kernel,class Converter>
CGAL::Surface_mesh<typename Kernel::Point_3> exact_component(VRef v,FRef f,const std::vector<int>& rows,Converter convert)
{
    using ExactMesh=CGAL::Surface_mesh<typename Kernel::Point_3>;
    using Vertex=typename ExactMesh::Vertex_index;
    ExactMesh m;
    std::map<int,Vertex> ids;
    const auto vertex=[&](int row) {
        const auto it=ids.find(row);
        if (it!=ids.end()) return it->second;
        return ids.emplace(row,m.add_vertex(convert(v(row,0),v(row,1),v(row,2)))).first->second;
    };
    for (const auto i:rows) {
        const auto a=vertex(f(i,0)),b=vertex(f(i,1)),c=vertex(f(i,2));
        if (m.add_face(a,b,c)==ExactMesh::null_face())
            throw std::runtime_error("Exact Nef mesh conversion rejected a face");
    }
    return m;
}

template<class Graph,class Converter>
Nef_mesh to_rows(const Graph& graph,Converter convert)
{
    using Vertex=typename boost::graph_traits<Graph>::vertex_descriptor;
    D v(checked_count(num_vertices(graph)),3);
    std::map<Vertex,int> ids;
    int i=0;
    for (const auto node:vertices(graph)) {
        const auto p=convert(get(CGAL::vertex_point,graph,node));
        v.row(i)=p;
        ids.emplace(node,i++);
    }
    Rings rows;
    rows.reserve(checked_count(num_faces(graph)));
    for (const auto f:faces(graph)) {
        std::vector<int> row;
        for (const auto node:CGAL::vertices_around_face(halfedge(f,graph),graph)) row.push_back(ids.at(node));
        rows.push_back(std::move(row));
    }
    check_rounded_mesh(v,rows);
    return {std::move(v),std::move(rows)};
}
}
