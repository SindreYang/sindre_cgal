// 仅此目标使用 CGAL CORE 精确多项式根构造锥方向及原生锥图。
#include <CGAL/Exact_predicates_exact_constructions_kernel_with_root_of.h>
#include "cone_graph_contract.h"
#include "exact_curve_rounding.h"
#include <nanobind/stl/pair.h>

namespace {
using namespace cone_graphs;
using K=CGAL::Exact_predicates_exact_constructions_kernel_with_root_of;
using FT=K::FT;
constexpr unsigned max_exact_cones=64;

K::Direction_2 first_ray(unsigned cones,const D& axis)
{
    check_axis(cones,axis,max_exact_cones);
    return {FT(axis(0,0)),FT(axis(0,1))};
}

Result make_graph(const D& rows,unsigned cones,const D& axis,int selection,bool yao,bool directed)
{
    return graph_mode<K>(rows,cones,first_ray(cones,axis),selection,yao,directed);
}

std::tuple<D,D,D> get_boundaries(unsigned cones,const D& axis)
{
    const auto rays=boundaries<K>(cones,first_ray(cones,axis));
    D out(cones,2),lower(cones,2),upper(cones,2);
    for (unsigned i=0;i<cones;++i) {
        const K::Vector_2 ray=rays[i].vector();
        const FT length=CGAL::sqrt(ray.squared_length());
        if (length<=0) throw std::runtime_error("CGAL returned an invalid zero cone direction");
        for (int j=0;j<2;++j) {
            const FT value=ray[j]/length;
            const auto [lo,hi]=CGAL::to_interval(value);
            const double center=exact_curve::rounded<FT>(value);
            if (!std::isfinite(lo) || !std::isfinite(hi) || !std::isfinite(center)
                || FT(lo)>value || FT(hi)<value || lo>hi || center<lo || center>hi)
                throw std::runtime_error("CGAL did not return a valid exact cone interval");
            lower(i,j)=lo; upper(i,j)=hi;
            out(i,j)=center;
        }
    }
    return {std::move(out),std::move(lower),std::move(upper)};
}
}

NB_MODULE(_cone_graphs_exact,m)
{
    m.def("make_graph",&make_graph,"points"_a,"cones"_a,"direction"_a,"selection"_a,"yao"_a,"directed"_a=false);
    m.def("get_boundaries",&get_boundaries);
}
