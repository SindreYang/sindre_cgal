// 平面原生最小椭圆、平行四边形、条带、L∞ 多中心与包围圆支撑点。
#include "enclosing_ellipse_contract.h"
#include <nanobind/stl/pair.h>
#include <CGAL/Cartesian.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Min_circle_2.h>
#include <CGAL/Min_circle_2_traits_2.h>
#include <CGAL/Min_ellipse_2.h>
#include <CGAL/Min_ellipse_2_traits_2.h>
#include <CGAL/Random.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/min_quadrilateral_2.h>
#include <CGAL/rectangular_p_center_2.h>
#include <CGAL/squared_distance_2.h>
#include <array>
#include <limits>

namespace {
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using Point=K::Point_2;
using D=compas::RowMatrixXd;
using A=Eigen::Ref<const D>;

std::vector<Point> point_rows(A x)
{
    if (x.cols()!=2 || x.rows()==0 || x.rows()>100000 || !x.allFinite() || (x.cwiseAbs().array()>1e100).any())
        throw std::invalid_argument("Expected a finite nonempty (N,2) point array");
    std::vector<Point> p;
    p.reserve(x.rows());
    for (Eigen::Index i=0;i<x.rows();++i) p.emplace_back(x(i,0),x(i,1));
    return p;
}

D array(const std::vector<Point>& points)
{
    D out(points.size(),2);
    for (std::size_t i=0;i<points.size();++i)
        out.row(i)<<CGAL::to_double(points[i].x()),CGAL::to_double(points[i].y());
    if (!out.allFinite()) throw std::runtime_error("Enclosing coordinates cannot be exported");
    return out;
}

std::vector<Point> hull(A x)
{
    const auto p=point_rows(x);
    std::vector<Point> h;
    CGAL::convex_hull_2(p.begin(),p.end(),std::back_inserter(h));
    if (h.size()<3) throw std::invalid_argument("The enclosing polygon needs non-collinear points");
    return h;
}

auto ellipse(A x)
{
    if (x.cols()!=2 || x.rows()>10000) throw std::invalid_argument("Expected a (N,2) ellipse point set");
    const enclosing_ellipse::Frame frame(x);
    // 原生 Min_ellipse_2 的圆锥接口使用非惰性表示；有理笛卡儿核
    // 保持同样的精确谓词，不为其余包围体改变既有核。
    using EK=CGAL::Cartesian<CGAL::Exact_rational>;
    std::vector<EK::Point_2> pts;
    pts.reserve(frame.points.rows());
    for (Eigen::Index i=0;i<frame.points.rows();++i)
        pts.emplace_back(EK::FT(frame.points(i,0)),EK::FT(frame.points(i,1)));
    CGAL::Random rng(0);
    CGAL::Min_ellipse_2<CGAL::Min_ellipse_2_traits_2<EK>> result(pts.begin(),pts.end(),true,rng);
    if (result.is_degenerate()) throw std::invalid_argument("The minimum ellipse is degenerate");
    double r,s,t,u,v,w;
    result.ellipse().double_coefficients(r,s,t,u,v,w);
    D form(2,2);
    form<<r,t*.5,t*.5,s;
    Eigen::VectorXd linear(2);
    linear<<u,v;
    return enclosing_ellipse::normalize(frame,std::move(form),std::move(linear),w);
}

D parallelogram(A x)
{
    const auto h=hull(x);
    std::vector<Point> result;
    CGAL::min_parallelogram_2(h.cbegin(),h.cend(),std::back_inserter(result));
    if (result.size()!=4) throw std::runtime_error("CGAL did not output four support corners");
    return array(result);
}

std::pair<D,double> strip(A x)
{
    const auto h=hull(x);
    std::vector<K::Line_2> supports;
    CGAL::min_strip_2(h.cbegin(),h.cend(),std::back_inserter(supports));
    if (supports.size()!=2) throw std::runtime_error("CGAL did not output two strip lines");
    D out(2,3);
    for (int i=0;i<2;++i) {
        const auto& l=supports[i];
        Eigen::Vector2d n(CGAL::to_double(l.a()),CGAL::to_double(l.b()));
        const auto len=std::hypot(n.x(),n.y());
        if (!(len>0.) || !std::isfinite(len)) throw std::runtime_error("Unrepresentable strip line");
        out.row(i)<<n.x()/len,n.y()/len,CGAL::to_double(l.c())/len;
    }
    const auto r=std::sqrt(CGAL::to_double(CGAL::squared_distance(supports[0].point(0),supports[1])));
    if (!out.allFinite() || !std::isfinite(r)) throw std::runtime_error("Unrepresentable strip width");
    return {std::move(out),r};
}

std::pair<D,double> centers(A x,int count)
{
    if (count<2 || count>4 || x.rows()>2500)
        throw std::invalid_argument("Rectangular centers must number 2, 3 or 4 and input is capped at 2500 points");
    auto pts=point_rows(x);
    std::sort(pts.begin(),pts.end());
    pts.erase(std::unique(pts.begin(),pts.end()),pts.end());
    std::vector<Point> result;
    K::FT r(0);
    CGAL::rectangular_p_center_2(pts.begin(),pts.end(),std::back_inserter(result),r,count);
    if (result.empty() || result.size()>static_cast<std::size_t>(count))
        throw std::runtime_error("Invalid number of native rectangular centers");
    // 原生中心对应平面 L∞ 覆盖，而非欧氏球；直接验证输出中心的覆盖半径。
    K::FT cover(0);
    for (const auto& p:pts) {
        auto dist=[&](const Point& q) {return (std::max)(CGAL::abs(q.x()-p.x()),CGAL::abs(q.y()-p.y()));};
        auto closest=dist(result[0]);
        for (const auto& q:result) closest=(std::min)(closest,dist(q));
        cover=(std::max)(cover,closest);
    }
    if (cover>r) throw std::runtime_error("Native centers do not cover all points within the reported side length");
    return {array(result),CGAL::to_double(cover)};
}

auto circle_support(A x)
{
    const auto p=point_rows(x);
    CGAL::Random rng(0);
    CGAL::Min_circle_2<CGAL::Min_circle_2_traits_2<K>> m(p.begin(),p.end(),true,rng);
    const auto center=m.circle().center();
    const double radius=std::sqrt(CGAL::to_double(m.circle().squared_radius()));
    Eigen::Vector2d coords(CGAL::to_double(center.x()),CGAL::to_double(center.y()));
    Eigen::VectorXi ids(m.number_of_support_points());
    Eigen::Index i=0;
    for (auto v=m.support_points_begin();v!=m.support_points_end();++v) {
        const auto it=std::find(p.begin(),p.end(),*v);
        if (it==p.end()) throw std::runtime_error("Native circle support is not an input point");
        ids(i++)=static_cast<int>(it-p.begin());
    }
    if (!coords.allFinite() || !std::isfinite(radius)) throw std::runtime_error("Unrepresentable circle");
    return std::make_tuple(coords,radius,std::move(ids));
}
} // namespace

NB_MODULE(_bounding_planar_modes,m)
{
    m.def("ellipse",&ellipse);
    m.def("parallelogram",&parallelogram);
    m.def("strip",&strip);
    m.def("centers",&centers);
    m.def("circle_support",&circle_support);
}
