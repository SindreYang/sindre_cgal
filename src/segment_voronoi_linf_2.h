// L∞ 原生分段直线对偶；原样保留两端射线、有限节点和站点编号。
#pragma once
#include "compas.h"
#include <CGAL/Polychain_2.h>
#include <CGAL/Object.h>
#include <cmath>
#include <limits>

namespace segment_linf {

template<class Direction>
Eigen::Vector2d direction(const Direction& d)
{
    const auto x=d.dx(),y=d.dy();
    const auto size=(std::max)(CGAL::abs(x),CGAL::abs(y));
    if (size==0) throw std::logic_error("Unexpected zero direction in native L-infinity Voronoi edge");
    Eigen::Vector2d value(CGAL::to_double(x/size),CGAL::to_double(y/size));
    if (!value.allFinite()) throw std::overflow_error("L-infinity Voronoi direction not representable");
    return value;
}

template<class Graph,class Id>
auto geometry(const Graph& graph,Id id)
{
    using Traits=typename Graph::Geom_traits;
    using Point=typename Graph::Point_2;
    using Line=CGAL::Polychainline_2<Traits>;
    using Ray=CGAL::Polychainray_2<Traits>;
    using Segment=CGAL::Polychainsegment_2<Traits>;
    std::vector<Eigen::Vector2i> sites;
    std::vector<int> kinds,offsets{0};
    std::vector<Eigen::Vector2d> vertices;
    std::vector<Eigen::Vector4d> tails;
    for (auto it=graph.finite_edges_begin();it!=graph.finite_edges_end();++it) {
        const auto& [f,i]=*it;
        const int a=id(f->vertex(graph.ccw(i))->site()), b=id(f->vertex(graph.cw(i))->site());
        const auto native=graph.primal(*it);
        const Line* line=CGAL::object_cast<Line>(&native);
        const Ray* ray=CGAL::object_cast<Ray>(&native);
        const Segment* seg=CGAL::object_cast<Segment>(&native);
        Eigen::Vector4d directions=Eigen::Vector4d::Constant(std::numeric_limits<double>::quiet_NaN());
        const auto collect=[&](const auto& curve) {
            if (curve.size()==0)
                throw std::runtime_error("CGAL emitted an empty L-infinity Voronoi polychain");
            for (const Point& p:curve) {
                if (vertices.size()>=static_cast<std::size_t>((std::numeric_limits<int>::max)()))
                    throw std::overflow_error("Too many L-infinity Voronoi vertices");
                Eigen::Vector2d q(CGAL::to_double(p.x()),CGAL::to_double(p.y()));
                if (!q.allFinite()) throw std::overflow_error("L-infinity Voronoi coordinates exceed float64");
                vertices.push_back(q);
            }
        };
        if (line) {
            collect(*line);
            directions.head<2>()=direction(line->get_incoming());
            directions.tail<2>()=direction(line->get_outgoing());
            kinds.push_back(2);
        } else if (ray) {
            collect(*ray);
            directions.tail<2>()=direction(ray->get_outgoing());
            kinds.push_back(1);
        } else if (seg) {
            collect(*seg);
            kinds.push_back(0);
        } else throw std::runtime_error("Unexpected native L-infinity Voronoi primitive");
        sites.emplace_back(a,b);
        offsets.push_back(static_cast<int>(vertices.size()));
        tails.push_back(directions);
    }
    compas::RowMatrixXi edges(sites.size(),2);
    compas::RowMatrixXd points(vertices.size(),2), rays(tails.size(),4);
    Eigen::VectorXi kind(kinds.size()), csr(offsets.size());
    std::copy(kinds.begin(),kinds.end(),kind.data());
    std::copy(offsets.begin(),offsets.end(),csr.data());
    for (Eigen::Index i=0;i<edges.rows();++i) { edges.row(i)=sites[i]; rays.row(i)=tails[i]; }
    for (Eigen::Index i=0;i<points.rows();++i) points.row(i)=vertices[i];
    return std::make_tuple(std::move(edges),std::move(kind),std::move(csr),std::move(points),std::move(rays));
}
} // namespace segment_linf
