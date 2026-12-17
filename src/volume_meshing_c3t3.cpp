// CGAL 原生 C3T3 到 Triangulation_3：保留体单元及显式角点、曲线边。
#include "volume_meshing_c3t3.h"
#include <CGAL/tetrahedral_remeshing.h>
#include <boost/property_map/property_map.hpp>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace volume_meshing {
namespace {
template<class Key>
struct Feature_map {
    using key_type=Key;
    using value_type=bool;
    using reference=bool;
    using category=boost::read_write_property_map_tag;
    std::set<Key>* values=nullptr;

    friend bool get(const Feature_map& map,const Key& key) {
        return map.values && map.values->contains(key);
    }
    friend void put(const Feature_map& map,const Key& key,bool value) {
        if (value) map.values->insert(key);
        else map.values->erase(key);
    }
};
}

std::pair<compas::RowMatrixXi,Eigen::VectorXi> convert_mesh_features(
    Mesh_complex&& mesh,const compas::RowMatrixXd& vertices,
    const compas::RowMatrixXi& cells,const Eigen::VectorXi& regions)
{
    using Vertex=Mesh_triangulation::Vertex_handle;
    using Edge=std::pair<Vertex,Vertex>;
    using Cell_key=std::array<int,4>;
    using Export_edge=std::array<int,2>;
    using Point=compas::Point;

    const auto native_vertices=mesh.triangulation().number_of_vertices();
    const auto expected_edges=mesh.number_of_edges_in_complex();
    const auto expected_corners=mesh.number_of_vertices_in_complex();
    const auto limit=static_cast<std::size_t>((std::numeric_limits<int>::max)());
    if (expected_edges>limit || expected_corners>limit)
        throw std::overflow_error("Mesh_3 feature indices exceed int32 capacity");
    // 只接 Mesh_3 生成且仍满足幂球性质的正则剖分；不把重划过的 C3T3 当输入。
    if (!mesh.triangulation().is_valid())
        throw std::runtime_error("Mesh_3 feature conversion requires a valid regular triangulation");

    std::set<Edge> feature_edges;
    std::set<Vertex> feature_corners;
    // 原生转移剖分，同时把标记写入两个映射。返回对象持有句柄，
    // 需要在 converted 生存期内完成读取；不向 Python 泄露句柄。
    const auto converted=CGAL::convert_to_triangulation_3(std::move(mesh),
        CGAL::parameters::edge_is_constrained_map(Feature_map<Edge>{&feature_edges})
            .vertex_is_constrained_map(Feature_map<Vertex>{&feature_corners}));
    if (converted.number_of_vertices()!=native_vertices || !converted.is_valid()
        || feature_edges.size()!=expected_edges || feature_corners.size()!=expected_corners)
        throw std::runtime_error("CGAL C3T3 conversion changed the vertex or feature counts");

    std::map<Point,int> exported;
    for (Eigen::Index i=0;i<vertices.rows();++i)
        if (!exported.emplace(Point(vertices(i,0),vertices(i,1),vertices(i,2)),static_cast<int>(i)).second)
            throw std::runtime_error("Mesh_3 conversion has coincident exported vertices");
    // 只用转换后确实存在的句柄映射到原输出 ID。外部单元的无关顶点不导出。
    std::map<const void*,int> exported_handles;
    for (Vertex v:converted.finite_vertex_handles()) {
        if (const auto it=exported.find(v->point().point()); it!=exported.end())
            exported_handles.emplace(v.operator->(),it->second);
    }
    if (exported_handles.size()!=exported.size())
        throw std::runtime_error("CGAL C3T3 conversion changed the exported point set");
    const auto id=[&](Vertex v) {
        const auto it=exported_handles.find(v.operator->());
        if (it==exported_handles.end())
            throw std::runtime_error("A converted CGAL handle is missing from the exported volume");
        return it->second;
    };

    std::map<Cell_key,int> expected_cells;
    for (Eigen::Index i=0;i<cells.rows();++i) {
        Cell_key key{cells(i,0),cells(i,1),cells(i,2),cells(i,3)};
        std::sort(key.begin(),key.end());
        if (!expected_cells.emplace(key,regions(i)).second)
            throw std::runtime_error("Duplicate interior tetrahedron before CGAL C3T3 conversion");
    }
    for (const auto c:converted.finite_cell_handles()) {
        const int region=c->subdomain_index();
        if (!region) continue;
        Cell_key key{id(c->vertex(0)),id(c->vertex(1)),id(c->vertex(2)),id(c->vertex(3))};
        std::sort(key.begin(),key.end());
        const auto it=expected_cells.find(key);
        if (it==expected_cells.end() || it->second!=region)
            throw std::runtime_error("CGAL C3T3 conversion changed an interior cell or its region");
        expected_cells.erase(it);
    }
    if (!expected_cells.empty())
        throw std::runtime_error("CGAL C3T3 conversion lost interior tetrahedra");

    std::set<Export_edge> edge_ids;
    for (const auto& [a,b]:feature_edges) {
        const int ia=id(a), ib=id(b);
        if (ia==ib || !edge_ids.insert({(std::min)(ia,ib),(std::max)(ia,ib)}).second)
            throw std::runtime_error("CGAL C3T3 conversion returned an invalid feature edge");
    }
    std::set<int> corner_ids;
    for (Vertex corner:feature_corners) {
        if (!corner_ids.insert(id(corner)).second)
            throw std::runtime_error("CGAL C3T3 conversion returned a duplicate feature corner");
    }
    compas::RowMatrixXi edges(edge_ids.size(),2);
    Eigen::VectorXi corners(corner_ids.size());
    Eigen::Index i=0;
    for (const auto& edge:edge_ids) edges.row(i++)<<edge[0],edge[1];
    i=0;
    for (const int corner:corner_ids) corners(i++)=corner;
    return {std::move(edges),std::move(corners)};
}
}
