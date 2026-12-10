// CGAL 原始局部权重和三角区域分配，批量返回数值而不组装求解器。
#include "compas.h"
#include <CGAL/Weights/authalic_weights.h>
#include <CGAL/Weights/barycentric_region_weights.h>
#include <CGAL/Weights/cotangent_weights.h>
#include <CGAL/Weights/discrete_harmonic_weights.h>
#include <CGAL/Weights/mean_value_weights.h>
#include <CGAL/Weights/mixed_voronoi_region_weights.h>
#include <CGAL/Weights/tangent_weights.h>
#include <CGAL/Weights/triangular_region_weights.h>
#include <CGAL/Weights/uniform_region_weights.h>
#include <CGAL/Weights/wachspress_weights.h>
#include <type_traits>

namespace {
using K=compas::Kernel;
using Matrix=compas::RowMatrixXd;
namespace W=CGAL::Weights;

template<int D>
auto point(const Matrix& packed,Eigen::Index i,int j)
{
    if constexpr (D==2) return K::Point_2(packed(i,j*D),packed(i,j*D+1));
    else return K::Point_3(packed(i,j*D),packed(i,j*D+1),packed(i,j*D+2));
}

void check(const Matrix& rows,int d,int count)
{
    if ((d!=2 && d!=3) || rows.cols()!=d*count || !rows.allFinite())
        throw std::invalid_argument("Expected finite packed plane or space coordinates");
    if (rows.size() && rows.cwiseAbs().maxCoeff()>1e60)
        throw std::invalid_argument("Rescale coordinates before local weight computation");
}

template<int D>
double weight(const Matrix& rows,Eigen::Index i,int m)
{
    const auto a=point<D>(rows,i,0),b=point<D>(rows,i,1),c=point<D>(rows,i,2),q=point<D>(rows,i,3);
    if (CGAL::collinear(a,b,q) || CGAL::collinear(b,c,q))
        throw std::invalid_argument("Degenerate local weight stencil");
    switch(m) {
        case 0: return W::cotangent_weight(a,b,c,q,K{});
        case 1: return W::authalic_weight(a,b,c,q,K{});
        case 2: return W::discrete_harmonic_weight(a,b,c,q,K{});
        case 3: return W::mean_value_weight(a,b,c,q,K{});
        case 4: return W::tangent_weight(a,b,c,q,K{});
        case 5: return W::wachspress_weight(a,b,c,q,K{});
        default: throw std::invalid_argument("Unknown local weight method");
    }
}

template<int D>
double area(const Matrix& rows,Eigen::Index i,int m)
{
    const auto a=point<D>(rows,i,0),b=point<D>(rows,i,1),c=point<D>(rows,i,2);
    if (CGAL::collinear(a,b,c)) throw std::invalid_argument("Degenerate triangle");
    switch(m) {
        case 0: return W::triangular_area(a,b,c,K{});
        case 1: return W::barycentric_area(a,b,c,K{});
        case 2: return W::mixed_voronoi_area(a,b,c,K{});
        case 3: return W::uniform_area(a,b,c,K{});
        default: throw std::invalid_argument("Unknown region area method");
    }
}

Eigen::VectorXd evaluate(const Matrix& rows,int d,int method,bool is_area)
{
    check(rows,d,is_area?3:4);
    Eigen::VectorXd out(rows.rows());
    for (Eigen::Index i=0;i<rows.rows();++i) {
        out(i)=is_area?(d==2?area<2>(rows,i,method):area<3>(rows,i,method)):
                       (d==2?weight<2>(rows,i,method):weight<3>(rows,i,method));
        if (!std::isfinite(out(i))) throw std::runtime_error("Local weight is not finite");
    }
    return out;
}
}

NB_MODULE(_local_geometry_weights,m)
{
    m.def("evaluate",&evaluate,"points"_a,"dimension"_a,"method"_a,"is_area"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
