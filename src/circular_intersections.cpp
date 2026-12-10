// CGAL 精确圆核：分开表示孤立交点及重合圆/圆弧。
#include "compas.h"
#include <CGAL/Exact_circular_kernel_2.h>
#include <CGAL/Circular_kernel_intersections.h>
#include <CGAL/Root_of_traits.h>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <variant>
#include <vector>

namespace {
using K = CGAL::Exact_circular_kernel_2;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using ArcPoint = K::Circular_arc_point_2;
using Hit = std::pair<ArcPoint,unsigned int>;
using Arc = K::Circular_arc_2;
using Circle = K::Circle_2;
using Point = K::Point_2;

Circle circle(const Eigen::Vector3d& spec)
{
    if (!spec.allFinite() || spec[2]<=0.)
        throw std::invalid_argument("Expected finite circle center and positive radius");
    const K::FT r(spec[2]);
    return Circle(Point(spec[0],spec[1]),r*r);
}

Point point(Rows p,Eigen::Index row) { return Point(p(row,0),p(row,1)); }

void validate(Rows p,int n)
{
    if (p.rows()!=n || p.cols()!=2 || !p.allFinite())
        throw std::invalid_argument("Expected finite two-dimensional coordinates with the specified row count");
}

Arc arc(Rows p)
{
    validate(p,3);
    Point a=point(p,0),b=point(p,1),c=point(p,2);
    const auto orient=K().orientation_2_object()(a,b,c);
    if (orient==CGAL::COLLINEAR)
        throw std::invalid_argument("Circular arc needs three distinct noncollinear points");
    // 圆核总按逆时针处理端点；保证调用方给的中点位于所选几何弧上。
    if (orient==CGAL::CLOCKWISE) std::swap(a,c);
    return Arc(a,b,c);
}

bool less(const ArcPoint& a,const ArcPoint& b)
{
    return K().compare_xy_2_object()(a,b)==CGAL::SMALLER;
}

// CGAL 的快速代数数近似在极大/极小量纲或抵消时可能不可靠；
// 用相邻 float64 对照精确值。仅近似不能夹住结果时搜索有序二进制值。
template<class Exact>
double rounded(const Exact& exact)
{
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(std::uint64_t));
    const bool negative=exact<K::FT(0);
    const Exact value=negative ? -exact : exact;
    const double cap=(std::numeric_limits<double>::max)();
    if (value>K::FT(cap))
        throw std::overflow_error("Exact circular result exceeds float64 range");
    double below=0.,above=cap;
    const double approx=CGAL::to_double(value);
    bool bracketed=false;
    if (std::isfinite(approx) && approx>=0.) {
        const K::FT candidate(approx);
        if (value==candidate) return negative ? -approx : approx;
        if (value<candidate && approx>0.) {
            above=approx;
            below=std::nextafter(approx,0.);
            bracketed=!(value<K::FT(below));
        } else if (value>candidate && approx<cap) {
            below=approx;
            above=std::nextafter(approx,cap);
            bracketed=!(value>K::FT(above));
        }
    }
    if (!bracketed) {
        std::uint64_t lo=0,hi=std::bit_cast<std::uint64_t>(cap);
        while (hi-lo>1) {
            const auto mid=lo+(hi-lo)/2;
            const double x=std::bit_cast<double>(mid);
            if (value<K::FT(x)) hi=mid;
            else lo=mid;
        }
        below=std::bit_cast<double>(lo);
        above=std::bit_cast<double>(hi);
    }
    const K::FT midpoint=(K::FT(below)+K::FT(above))/K::FT(2);
    const double out=(value>midpoint || (value==midpoint && (std::bit_cast<std::uint64_t>(below)&1)))
        ? above : below;
    return negative ? -out : out;
}

auto coordinates(const ArcPoint& p)
{
    return Eigen::Vector2d(rounded(p.x()),rounded(p.y()));
}

auto points(std::vector<Hit>& hits)
{
    std::sort(hits.begin(),hits.end(),[](const Hit& a,const Hit& b){return less(a.first,b.first);});
    compas::RowMatrixXd P(hits.size(),2);
    Eigen::VectorXi M(hits.size());
    for (std::size_t i=0;i<hits.size();++i) {
        P.row(i)=coordinates(hits[i].first);
        M[i]=static_cast<int>(hits[i].second);
        if (i && P.row(i)==P.row(i-1))
            throw std::runtime_error("Distinct circular intersection points collapse in float64 output");
    }
    return std::make_tuple(std::move(P),std::move(M));
}

template<class A,class B>
auto intersections(const A& a,const B& b)
{
    std::vector<typename CGAL::CK2_Intersection_traits<K,A,B>::type> intersections;
    CGAL::intersection(a,b,std::back_inserter(intersections));
    return intersections;
}

auto circles(const Eigen::Vector3d& a,const Eigen::Vector3d& b)
{
    std::vector<Hit> hits;
    bool coincident=false;
    for (const auto& result: intersections(circle(a),circle(b))) {
        if (const auto* p=std::get_if<Hit>(&result)) hits.push_back(*p);
        else if (std::holds_alternative<Circle>(result)) coincident=true;
        else throw std::runtime_error("Unexpected circle intersection type");
    }
    auto [P,M]=points(hits);
    return std::make_tuple(std::move(P),std::move(M),coincident);
}

auto line_circle(Rows line,const Eigen::Vector3d& c)
{
    validate(line,2);
    const auto a=point(line,0),b=point(line,1);
    if (a==b) throw std::invalid_argument("An infinite line requires distinct points");
    std::vector<Hit> hits;
    for (const auto& result: intersections(K::Line_2(a,b),circle(c))) {
        if (const auto* p=std::get_if<Hit>(&result)) hits.push_back(*p);
        else throw std::runtime_error("Unexpected line-circle intersection type");
    }
    return points(hits);
}

auto arcs(Rows a,Rows b)
{
    std::vector<Hit> hits;
    std::vector<Arc> shared;
    for (const auto& result: intersections(arc(a),arc(b))) {
        if (const auto* p=std::get_if<Hit>(&result)) hits.push_back(*p);
        else if (const auto* overlap=std::get_if<Arc>(&result)) shared.push_back(*overlap);
        else throw std::runtime_error("Unexpected circular arc intersection type");
    }
    std::sort(shared.begin(),shared.end(),[](const Arc& a,const Arc& b) {
        if (less(a.source(),b.source())) return true;
        if (less(b.source(),a.source())) return false;
        return less(a.target(),b.target());
    });
    compas::RowMatrixXd A(shared.size(),7);
    for (std::size_t i=0;i<shared.size();++i) {
        const auto& s=shared[i];
        const auto start=coordinates(s.source()), end=coordinates(s.target());
        const auto c=s.center();
        const Eigen::Vector2d center(rounded(c.x()),rounded(c.y()));
        const double r=rounded(CGAL::make_sqrt(s.squared_radius()));
        if (r<=0. || start==end)
            throw std::runtime_error("Circular overlap cannot be represented in float64");
        A.row(i) << center.x(),center.y(),r,start.x(),start.y(),end.x(),end.y();
    }
    auto [P,M]=points(hits);
    return std::make_tuple(std::move(P),std::move(M),std::move(A));
}
}

NB_MODULE(_circular_intersections,m)
{
    m.def("circles",&circles,"first"_a,"second"_a);
    m.def("line_circle",&line_circle,"line"_a,"circle"_a);
    m.def("arcs",&arcs,"first"_a,"second"_a);
}
