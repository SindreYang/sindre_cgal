// 原生近似锥方向、Theta/Yao 无向默认和有向输出。
#include "cone_graph_contract.h"
#include <nanobind/stl/pair.h>

namespace {
using namespace cone_graphs;
using K=compas::Kernel;

K::Direction_2 first_ray(unsigned cones,const D& axis)
{
    check_axis(cones,axis,4096);
    const double divisor=axis.cwiseAbs().maxCoeff();
    return {axis(0,0)/divisor,axis(0,1)/divisor};
}

Result make_graph(const D& rows,unsigned cones,const D& axis,int selection,bool yao,bool directed)
{
    const auto direction=first_ray(cones,axis);
    if (directed && rows.size() && (!rows.allFinite() || rows.cwiseAbs().maxCoeff()>std::sqrt((std::numeric_limits<double>::max)())/32.))
        throw std::invalid_argument("Point magnitude is unsafe for float64 directed cone graph constructions");
    return graph_mode<K>(rows,cones,direction,selection,yao,directed);
}

D get_boundaries(unsigned cones,const D& axis)
{
    const auto rays=boundaries<K>(cones,first_ray(cones,axis));
    D out(cones,2);
    for (unsigned i=0;i<cones;++i) {
        const double x=rays[i].dx(),y=rays[i].dy();
        const double length=std::hypot(x,y);
        if (!(length>0.) || !std::isfinite(length)) throw std::runtime_error("CGAL returned an invalid approximate cone direction");
        out.row(i)<<x/length,y/length;
    }
    return out;
}
}

NB_MODULE(_cone_graphs,m)
{
    m.def("make_graph",&make_graph,"points"_a,"cones"_a,"direction"_a,"selection"_a,"yao"_a,"directed"_a=false,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("get_boundaries",&get_boundaries,nb::call_guard<nb::gil_scoped_release>());
}
