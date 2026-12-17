// 额外原生权重：普通 Voronoi、逆距离、Shepard 和二维三点参数族。
#include "compas.h"
#include <CGAL/Weights/inverse_distance_weights.h>
#include <CGAL/Weights/shepard_weights.h>
#include <CGAL/Weights/three_point_family_weights.h>
#include <CGAL/Weights/voronoi_region_weights.h>
#include <cmath>
#include <stdexcept>

namespace {
namespace W=CGAL::Weights;
using K=compas::Kernel;
using D=compas::RowMatrixXd;
using A=Eigen::Ref<const D>;

void check(A a)
{
    if (!a.allFinite() || (a.cwiseAbs().array()>1e80).any())
        throw std::invalid_argument("Expected representable finite coordinates");
}

Eigen::VectorXd distance(A sites,A query,bool inverse,double order)
{
    check(sites);check(query);
    if ((sites.cols()!=2 && sites.cols()!=3) || query.cols()!=sites.cols() ||
        (query.rows()!=1 && query.rows()!=sites.rows()) || !std::isfinite(order) || order<0. || order>16.)
        throw std::invalid_argument("Expected 2D or 3D sites, matching queries and power in [0,16]");
    Eigen::VectorXd out(sites.rows());
    const auto get=[&](const auto& p,const auto& q) {
        if (p==q) throw std::invalid_argument("Distinct points are required for distance weights");
        return inverse?W::inverse_distance_weight(p,q):W::shepard_weight(p,q,order);
    };
    for (Eigen::Index i=0;i<sites.rows();++i) {
        const auto j=query.rows()==1?0:i;
        if (sites.cols()==2)
            out(i)=get(K::Point_2(sites(i,0),sites(i,1)),K::Point_2(query(j,0),query(j,1)));
        else
            out(i)=get(K::Point_3(sites(i,0),sites(i,1),sites(i,2)),K::Point_3(query(j,0),query(j,1),query(j,2)));
    }
    if (!out.allFinite() || (out.array()<=0.).any())
        throw std::runtime_error("Distance weight is not representable as positive float64");
    return out;
}

D voronoi(A items,int dim)
{
    check(items);
    if ((dim!=2 && dim!=3) || items.cols()!=3*dim)
        throw std::invalid_argument("Expected flattened 2D or 3D triangles");
    D out(items.rows(),3);
    const auto area=[&](const auto& a,const auto& b,const auto& c,Eigen::Index i) {
        if (CGAL::collinear(a,b,c)) throw std::invalid_argument("Voronoi regions need nondegenerate triangles");
        out.row(i)<<W::voronoi_area(c,a,b),W::voronoi_area(a,b,c),W::voronoi_area(b,c,a);
    };
    for (Eigen::Index i=0;i<items.rows();++i) {
        if (dim==2)
            area(K::Point_2(items(i,0),items(i,1)),K::Point_2(items(i,2),items(i,3)),
                 K::Point_2(items(i,4),items(i,5)),i);
        else
            area(K::Point_3(items(i,0),items(i,1),items(i,2)),K::Point_3(items(i,3),items(i,4),items(i,5)),
                 K::Point_3(items(i,6),items(i,7),items(i,8)),i);
    }
    if (!out.allFinite()) throw std::runtime_error("Voronoi area cannot be represented");
    return out;
}

Eigen::VectorXd three_points(A rows,double exponent)
{
    check(rows);
    if (rows.cols()!=8 || !std::isfinite(exponent) || exponent<0. || exponent>8.)
        throw std::invalid_argument("Expected 3 ordered points and a query in 2D, and power in [0,8]");
    Eigen::VectorXd out(rows.rows());
    for (Eigen::Index i=0;i<rows.rows();++i) {
        const K::Point_2 a(rows(i,0),rows(i,1)),b(rows(i,2),rows(i,3)),
                          c(rows(i,4),rows(i,5)),q(rows(i,6),rows(i,7));
        if (b==a || b==c || a==c || CGAL::collinear(a,b,q) || CGAL::collinear(b,c,q))
            throw std::invalid_argument("Degenerate three-point weight neighborhood");
        out(i)=W::three_point_family_weight(a,b,c,q,exponent);
    }
    if (!out.allFinite()) throw std::runtime_error("Three-point weight cannot be represented");
    return out;
}
} // namespace

NB_MODULE(_geometry_weight_modes,m)
{
    m.def("distance",&distance);
    m.def("voronoi",&voronoi);
    m.def("three_points",&three_points);
}
