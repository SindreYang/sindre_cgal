// 原生 CGAL 锥图与锥边界的公共数组桥接，核的精度由独立模块决定。
#pragma once
#include "compas.h"
#include <CGAL/Compute_cone_boundaries_2.h>
#include <CGAL/Construct_theta_graph_2.h>
#include <CGAL/Construct_yao_graph_2.h>
#include <algorithm>
#include <cmath>
#include <type_traits>
#include <limits>
#include <set>

namespace cone_graphs {
using D=compas::RowMatrixXd;
using I=compas::RowMatrixXi;
using Lengths=Eigen::VectorXd;
using Result=std::pair<I,Lengths>;

inline void check_axis(unsigned cones,const D& direction,unsigned upper)
{
    if (cones<2 || cones>upper) throw std::invalid_argument("Cone count outside the supported kernel range");
    if (direction.rows()!=1 || direction.cols()!=2 || !direction.allFinite()
        || (direction(0,0)==0. && direction(0,1)==0.))
        throw std::invalid_argument("Expected a finite nonzero plane direction");
}

template<class Kernel,class DirectionTag>
Result graph(const D& rows,unsigned cones,const typename Kernel::Direction_2& direction,int selection,bool yao)
{
    if (rows.cols()!=2 || !rows.allFinite() || rows.rows()>(std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite Nx2 points with int32-compatible indices");
    if (selection<0 || selection>2) throw std::invalid_argument("Invalid cone selection");
    using P=typename Kernel::Point_2;
    using Graph=boost::adjacency_list<boost::listS,boost::vecS,DirectionTag,P>;
    std::vector<P> points;
    std::set<P,typename Kernel::Less_xy_2> unique;
    points.reserve(rows.rows());
    for (Eigen::Index i=0;i<rows.rows();++i) {
        const P p(rows(i,0),rows(i,1));
        if (!unique.insert(p).second) throw std::invalid_argument("Coincident input points are ambiguous");
        points.push_back(p);
    }

    Graph native;
    if (points.size()>=2) {
        const auto subset=static_cast<CGAL::Cones_selected>(selection);
        if (yao) CGAL::Construct_yao_graph_2<Kernel,Graph>(cones,direction,subset)(points.begin(),points.end(),native);
        else CGAL::Construct_theta_graph_2<Kernel,Graph>(cones,direction,subset)(points.begin(),points.end(),native);
    }
    std::vector<std::pair<int,int>> arcs;
    const auto [begin,end]=boost::edges(native);
    for (auto e=begin;e!=end;++e) {
        int a=static_cast<int>(boost::source(*e,native)),b=static_cast<int>(boost::target(*e,native));
        if (a==b) continue;
        if constexpr (std::is_same_v<DirectionTag,boost::undirectedS>) {
            if (a>b) std::swap(a,b);
        }
        arcs.emplace_back(a,b);
    }
    if constexpr (std::is_same_v<DirectionTag,boost::undirectedS>) {
        std::sort(arcs.begin(),arcs.end());
        arcs.erase(std::unique(arcs.begin(),arcs.end()),arcs.end());
    }
    I ids(arcs.size(),2);
    Lengths lengths(arcs.size());
    Eigen::Index i=0;
    for (const auto& [a,b]:arcs) {
        ids.row(i)<<a,b;
        const double length=std::hypot(rows(a,0)-rows(b,0),rows(a,1)-rows(b,1));
        if (!std::isfinite(length)) throw std::overflow_error("Edge length exceeds float64");
        lengths(i++)=length;
    }
    return {std::move(ids),std::move(lengths)};
}

template<class Kernel>
Result graph_mode(const D& rows,unsigned cones,const typename Kernel::Direction_2& direction,int selection,bool yao,bool directed)
{
    if (directed) return graph<Kernel,boost::directedS>(rows,cones,direction,selection,yao);
    return graph<Kernel,boost::undirectedS>(rows,cones,direction,selection,yao);
}

template<class Kernel>
std::vector<typename Kernel::Direction_2> boundaries(unsigned cones,const typename Kernel::Direction_2& first)
{
    std::vector<typename Kernel::Direction_2> rays(cones);
    CGAL::Compute_cone_boundaries_2<Kernel> compute;
    if (compute(cones,first,rays.begin())!=rays.end())
        throw std::runtime_error("CGAL returned an incomplete cone fan");
    return rays;
}
}
