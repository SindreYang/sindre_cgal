// 导出 CGAL 适配器实际半边、有限顶点和区域环；不把无穷远替换成有限值。
#pragma once
#include "compas.h"
#include <CGAL/Voronoi_diagram_2.h>
#include <cmath>
#include <map>
#include <tuple>
#include <limits>

namespace voronoi_topology {
using Matrix=compas::RowMatrixXd;
using Indices=compas::RowMatrixXi;

template<class VD,class Id>
auto topology(const VD& vd,Id id)
{
    using V=typename VD::Vertex_handle;
    using E=typename VD::Halfedge_handle;
    using F=typename VD::Face_handle;
    std::map<V,int> vertices;
    std::map<E,int> edges;
    std::map<F,int> faces;
    const auto limit=static_cast<std::size_t>((std::numeric_limits<int>::max)());
    const auto append=[&](auto& table,const auto& handle) {
        if (table.size()>=limit) throw std::overflow_error("Voronoi topology exceeds int32 capacity");
        table.emplace(handle,static_cast<int>(table.size()));
    };
    for (auto it=vd.vertices_begin();it!=vd.vertices_end();++it) append(vertices,V(*it));
    for (auto it=vd.halfedges_begin();it!=vd.halfedges_end();++it) append(edges,E(*it));
    for (auto it=vd.faces_begin();it!=vd.faces_end();++it) append(faces,F(*it));

    using Point=typename VD::Point_2;
    std::map<std::pair<double,double>,Point> seen;
    Matrix xyz(vertices.size(),2);
    for (const auto& [v,row]:vertices) {
        const auto point=v->point();
        const auto x=CGAL::to_double(point.x()), y=CGAL::to_double(point.y());
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::overflow_error("Native Voronoi center exceeds float64 coordinates");
        const auto [it,inserted]=seen.emplace(std::make_pair(x,y),point);
        // 身份策略允许真正重合的多个拓扑顶点，不得把它们强行合并。
        if (!inserted && it->second!=point)
            throw std::overflow_error("Distinct native Voronoi vertices collide at float64 precision");
        xyz.row(row)<<x,y;
    }

    Indices directed(edges.size(),6);
    for (const auto& [h,row]:edges)
        directed.row(row)<< (h->has_source()?vertices.at(h->source()):-1),
            (h->has_target()?vertices.at(h->target()):-1),
            edges.at(h->opposite()),edges.at(h->next()),edges.at(h->previous()),faces.at(h->face());

    Indices regions(faces.size(),3);
    for (const auto& [f,row]:faces)
        regions.row(row)<<id(f->dual()), (vd.dual().dimension()<1?-1:edges.at(f->halfedge())), f->is_unbounded();
    return std::make_tuple(std::move(xyz),std::move(directed),std::move(regions));
}

template<class AT,class AP,class DG,class Id>
auto adapt(const DG& native,Id id)
{
    const CGAL::Voronoi_diagram_2<DG,AT,AP> vd(native,false);
    return topology(vd,id);
}
} // namespace voronoi_topology
