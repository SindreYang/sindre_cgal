// 多维包围体保持 CGAL 原生问题，显式限制计算规模和输出精度。
#include "enclosing_ellipse_contract.h"
#include <CGAL/Approximate_min_ellipsoid_d.h>
#include <CGAL/Approximate_min_ellipsoid_d_traits_d.h>
#include <CGAL/Cartesian_d.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Min_annulus_d.h>
#include <CGAL/Min_sphere_d.h>
#include <CGAL/Optimisation_d_traits_d.h>

namespace {
using Exact=CGAL::Exact_rational;
using EK=CGAL::Cartesian_d<Exact>;
using A=enclosing_ellipse::A;
using V=enclosing_ellipse::V;
using D=enclosing_ellipse::D;

template<typename K>
auto make_points(A x)
{
    using Point=typename K::Point_d;
    using Value=typename K::FT;
    std::vector<Point> points;
    points.reserve(x.rows());
    std::vector<Value> row(x.cols());
    for (Eigen::Index i=0;i<x.rows();++i) {
        for (Eigen::Index j=0;j<x.cols();++j) row[j]=Value(x(i,j));
        points.emplace_back(static_cast<int>(x.cols()),row.begin(),row.end());
    }
    return points;
}

void check(A x, int dim, int rows)
{
    if (x.rows()<1 || x.rows()>rows || x.cols()<1 || x.cols()>dim || !x.allFinite()
        || (x.cwiseAbs().array()>1e100).any())
        throw std::invalid_argument("Invalid or oversized array of enclosing points");
}

auto approximate_ellipsoid(A x,double eps)
{
    check(x,16,12000);
    if (x.cols()<2 || !std::isfinite(eps) || eps<1e-4 || eps>.5)
        throw std::invalid_argument("Ellipse approximation needs dimension 2–16 and epsilon in [0.0001,0.5]");
    const enclosing_ellipse::Frame frame(x);
    using DK=CGAL::Cartesian_d<double>;
    using Traits=CGAL::Approximate_min_ellipsoid_d_traits_d<DK,Exact>;
    const auto p=make_points<DK>(frame.points);
    const CGAL::Approximate_min_ellipsoid_d<Traits> ell(eps,p.cbegin(),p.cend());
    if (!ell.is_full_dimensional()) throw std::invalid_argument("Point set is not full-dimensional");
    const auto d=x.cols();
    D mat(d,d);
    V lin(d);
    for (Eigen::Index j=0;j<d;++j) {
        lin(j)=ell.defining_vector(j);
        for (Eigen::Index k=0;k<d;++k) mat(j,k)=ell.defining_matrix(j,k);
    }
    const double error=ell.achieved_epsilon();
    const auto constant=ell.defining_scalar()-(1.+error)*(d+1.);
    auto [center,form]=enclosing_ellipse::normalize(frame,std::move(mat),std::move(lin),constant);
    return std::make_tuple(std::move(center),std::move(form),error);
}

V coords(const EK::Point_d& p)
{
    V x(p.dimension());
    for (int j=0;j<p.dimension();++j) x(j)=CGAL::to_double(p.cartesian(j));
    if (!x.allFinite()) throw std::runtime_error("An exact center is not representable");
    return x;
}

auto sphere(A x)
{
    check(x,32,12000);
    const auto points=make_points<EK>(x);
    const CGAL::Min_sphere_d<CGAL::Optimisation_d_traits_d<EK>> m(points.begin(),points.end());
    if (m.squared_radius()<Exact(0) || !m.is_valid())
        throw std::runtime_error("Invalid CGAL exact enclosing sphere");
    const V center=coords(m.center());
    double radius=std::sqrt(CGAL::to_double(m.squared_radius()));
    // float64 输出中心可能舍入；只扩大到转换后实际所需的包围半径。
    for (Eigen::Index i=0;i<x.rows();++i) radius=(std::max)(radius,(x.row(i).transpose()-center).stableNorm());
    if (!std::isfinite(radius)) throw std::runtime_error("Unrepresentable enclosing sphere radius");
    Eigen::VectorXi supports(m.number_of_support_points());
    Eigen::Index i=0;
    for (auto it=m.support_points_begin();it!=m.support_points_end();++it) {
        auto origin=std::find(points.begin(),points.end(),*it);
        if (origin==points.end()) throw std::runtime_error("Native support point was not supplied");
        supports(i++)=static_cast<int>(origin-points.begin());
    }
    return std::make_tuple(center,radius,std::move(supports));
}

auto annulus(A x)
{
    check(x,20,3000);
    const auto points=make_points<EK>(x);
    const CGAL::Min_annulus_d<CGAL::Optimisation_d_traits_d<EK>> m(points.begin(),points.end());
    if (!m.is_valid() || m.squared_inner_radius()<Exact(0) || m.squared_inner_radius()>m.squared_outer_radius())
        throw std::runtime_error("Invalid CGAL minimum annulus");
    const V center=coords(m.center());
    double inner=std::sqrt(CGAL::to_double(m.squared_inner_radius())),outer=std::sqrt(CGAL::to_double(m.squared_outer_radius()));
    for (Eigen::Index i=0;i<x.rows();++i) {
        const double distance=(x.row(i).transpose()-center).stableNorm();
        inner=(std::min)(inner,distance);
        outer=(std::max)(outer,distance);
    }
    if (!std::isfinite(inner) || !std::isfinite(outer))
        throw std::runtime_error("An annulus radius is not representable");
    return std::make_tuple(center,inner,outer);
}
} // namespace

NB_MODULE(_bounding_nd_modes,m)
{
    m.def("approximate_ellipsoid",&approximate_ellipsoid);
    m.def("sphere",&sphere);
    m.def("annulus",&annulus);
}
