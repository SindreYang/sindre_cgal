// 精确凸包距离及见证点，支持低秩和任意输入维数。
#include "compas.h"
#include <CGAL/Homogeneous_d.h>
#include <CGAL/MP_Float.h>
#include <CGAL/Polytope_distance_d.h>
#include <CGAL/Polytope_distance_d_traits_d.h>
#include <CGAL/Quotient.h>
#include <cmath>
#include <limits>

namespace {
using Exact=CGAL::MP_Float;
using K=CGAL::Homogeneous_d<Exact>;
using Solver=CGAL::Polytope_distance_d<CGAL::Polytope_distance_d_traits_d<K>>;
using Matrix=compas::RowMatrixXd;
using Ids=Eigen::VectorXi;

std::vector<K::Point_d> points(const Matrix& m)
{
    const auto dim=static_cast<int>(m.cols());
    std::vector<K::Point_d> out;
    std::vector<Exact> v(dim+1,Exact(1));
    out.reserve(m.rows());
    for (Eigen::Index i=0;i<m.rows();++i) {
        for (int j=0;j<dim;++j) v[j]=Exact(m(i,j));
        out.emplace_back(dim,v.begin(),v.end());
    }
    return out;
}

template<class It>
Eigen::VectorXd witness(It first,It end,int dim)
{
    const std::vector<Exact> v(first,end);
    if (v.size()!=static_cast<std::size_t>(dim)+1 || v.back()==0)
        throw std::runtime_error("Invalid homogeneous witness point");
    Eigen::VectorXd p(dim);
    for (int j=0;j<dim;++j) p(j)=CGAL::to_double(CGAL::Quotient<Exact>(v[j],v.back()));
    if (!p.allFinite()) throw std::overflow_error("Witness point exceeds float64 range");
    return p;
}

template<class It>
Ids support(It first,It end,Eigen::Index rows)
{
    Ids ids(std::distance(first,end));
    Eigen::Index i=0;
    for (;first!=end;++first) {
        const auto index=*first;
        if (index<0 || index>=rows) throw std::runtime_error("Invalid support index");
        ids(i++)=static_cast<int>(index);
    }
    return ids;
}

std::tuple<double,Eigen::VectorXd,Eigen::VectorXd,Ids,Ids>
distance(const Matrix& a,const Matrix& b)
{
    const auto limit=(std::numeric_limits<int>::max)();
    if (a.rows()==0 || b.rows()==0 || a.cols()==0 || a.cols()!=b.cols() ||
        a.cols()>=limit || a.rows()+b.rows()>limit || !a.allFinite() || !b.allFinite())
        throw std::invalid_argument("Expected nonempty finite point sets of matching positive dimension");
    const auto left=points(a),right=points(b);
    const Solver solver(left.begin(),left.end(),right.begin(),right.end());
    if (!solver.is_finite() || !solver.is_valid()) throw std::runtime_error("CGAL convex distance failed");
    const auto numerator=solver.squared_distance_numerator();
    const auto denominator=solver.squared_distance_denominator();
    const double d=CGAL::to_double(CGAL::Quotient<Exact>(numerator,denominator));
    if (!std::isfinite(d) || d<0 || (d==0 && numerator!=0))
        throw std::overflow_error("Squared distance is outside float64 range");
    const auto dim=static_cast<int>(a.cols());
    auto p=witness(solver.realizing_point_p_coordinates_begin(),solver.realizing_point_p_coordinates_end(),dim);
    auto q=witness(solver.realizing_point_q_coordinates_begin(),solver.realizing_point_q_coordinates_end(),dim);
    if (d>0 && p==q) throw std::overflow_error("Distinct witnesses coincide at float64 precision");
    return {d,std::move(p),std::move(q),
            support(solver.support_points_p_indices_begin(),solver.support_points_p_indices_end(),a.rows()),
            support(solver.support_points_q_indices_begin(),solver.support_points_q_indices_end(),b.rows())};
}
}

NB_MODULE(_convex_distance,m)
{
    m.def("distance",&distance,"left"_a,"right"_a,nb::call_guard<nb::gil_scoped_release>());
}
