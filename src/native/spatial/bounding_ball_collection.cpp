// 使用 CGAL 的原生点/球两组 traits，保持精确模式的根式直到最终输出。
#include "compas.h"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Min_sphere_of_points_d_traits_3.h>
#include <CGAL/Min_sphere_of_spheres_d.h>
#include <CGAL/Min_sphere_of_spheres_d_traits_d.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Sqrt_extension.h>
#include <array>
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>

namespace {
using D=compas::RowMatrixXd;
using A=Eigen::Ref<const D>;
using R=CGAL::Exact_rational;
using P=Eigen::Vector3d;
using I=Eigen::VectorXi;
using V=Eigen::VectorXd;

void validate(A x)
{
    if (x.cols()!=3 || x.rows()==0 || x.rows()>30000 || !x.allFinite() || (x.cwiseAbs().array()>1e100).any())
        throw std::invalid_argument("Expected a representable nonempty (N,3) array");
}

template<class F,class X>
double to_double(const X& x,const F& disc)
{
    if constexpr (std::is_same_v<F,double>) return x;
    else {
        if (disc==F(0) || x.second==F(0)) return CGAL::to_double(x.first);
        return CGAL::to_double(CGAL::Sqrt_extension<F,F>(x.first,x.second,disc));
    }
}

template<class Traits,class Iterator>
auto solve(Iterator start,Iterator stop)
{
    CGAL::Min_sphere_of_spheres_d<Traits> m(start,stop);
    if (!m.is_valid()) throw std::runtime_error("Invalid CGAL minimum enclosing ball");
    const auto disc=m.discriminant();
    const auto it=m.center_cartesian_begin();
    P center(to_double(it[0],disc),to_double(it[1],disc),to_double(it[2],disc));
    const auto r=to_double(m.radius(),disc);
    if (!center.allFinite() || !std::isfinite(r) || r<0.)
        throw std::runtime_error("CGAL ball is not representable");
    std::vector<int> ids;
    for (auto v=m.support_begin();v!=m.support_end();++v) {
        const auto found=std::find(start,stop,*v);
        if (found==stop) throw std::runtime_error("Sphere support is not from the input");
        ids.push_back(static_cast<int>(found-start));
    }
    I support(ids.size());
    for (Eigen::Index i=0;i<support.size();++i) support(i)=ids[i];
    return std::make_tuple(center,r,std::move(support));
}

double check_cover(A x,const V& radii,const P& center,double r)
{
    double farthest=0.;
    double magnitude=(std::max)(r,center.cwiseAbs().maxCoeff());
    for (Eigen::Index i=0;i<x.rows();++i) {
        const double distance=(x.row(i).transpose()-center).stableNorm()+radii(i);
        if (!std::isfinite(distance)) throw std::runtime_error("Unrepresentable ball containment");
        farthest=(std::max)(farthest,distance);
        magnitude=(std::max)(magnitude,x.row(i).cwiseAbs().maxCoeff());
    }
    // 验证原生球；只接受可由 float64 中心、距离及半径舍入解释的误差。
    const double allowance=(32.*std::numeric_limits<double>::epsilon())*magnitude;
    if (farthest>r+allowance) throw std::runtime_error("Reported native minimum ball does not enclose its inputs");
    return (std::max)(r,farthest);
}

template<class F>
auto balls(A x,const V& radii)
{
    using K=CGAL::Cartesian_d<F>;
    using Traits=CGAL::Min_sphere_of_spheres_d_traits_d<K,F,3>;
    validate(x);
    if (radii.size()!=x.rows() || !radii.allFinite() || (radii.array()<0.).any()
        || (radii.array()>1e100).any() || (!std::is_same_v<F,double> && x.rows()>10000))
        throw std::invalid_argument("Expected one nonnegative representable radius per ball");
    std::vector<typename Traits::Sphere> sites;
    sites.reserve(x.rows());
    for (Eigen::Index i=0;i<x.rows();++i) {
        const std::array<F,3> q={F(x(i,0)),F(x(i,1)),F(x(i,2))};
        sites.emplace_back(typename K::Point_d(3,q.begin(),q.end()),F(radii(i)));
    }
    auto [c,r,support]=solve<Traits>(sites.begin(),sites.end());
    return std::make_tuple(c,check_cover(x,radii,c,r),std::move(support));
}

auto points_3(A x)
{
    validate(x);
    using K=CGAL::Simple_cartesian<R>;
    using Traits=CGAL::Min_sphere_of_points_d_traits_3<K,R>;
    std::vector<K::Point_3> p;
    p.reserve(x.rows());
    for (Eigen::Index i=0;i<x.rows();++i) p.emplace_back(R(x(i,0)),R(x(i,1)),R(x(i,2)));
    auto [c,r,support]=solve<Traits>(p.begin(),p.end());
    return std::make_tuple(c,check_cover(x,V::Zero(x.rows()),c,r),std::move(support));
}
} // namespace

NB_MODULE(_bounding_ball_collection,m)
{
    m.def("float_balls",&balls<double>);
    m.def("exact_balls",&balls<R>);
    m.def("points_3",&points_3);
}
