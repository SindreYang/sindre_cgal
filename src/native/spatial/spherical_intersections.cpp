// CGAL 三维精确球面核交集；解析输出不由网格近似替代。
#include "compas.h"
#include <CGAL/Exact_spherical_kernel_3.h>
#include <CGAL/Intersections_3/Plane_3_Sphere_3.h>
#include <CGAL/Intersections_3/Sphere_3_Sphere_3.h>
#include <CGAL/Root_of_traits.h>
#include <CGAL/Spherical_kernel_intersections.h>
#include <algorithm>
#include <array>
#include <iterator>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <variant>
#include <vector>

namespace {
using K = CGAL::Exact_spherical_kernel_3;
using Point = K::Point_3;
using ArcPoint = K::Circular_arc_point_3;
using Hit = std::pair<ArcPoint,unsigned int>;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using CircleSpec = Eigen::Matrix<double,7,1>;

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
        throw std::overflow_error("Exact spherical result exceeds float64 range");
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

K::Sphere_3 sphere(const Eigen::Vector4d& v)
{
    if (!v.allFinite() || v[3]<=0.)
        throw std::invalid_argument("Expected finite sphere center and positive radius");
    const K::FT r(v[3]);
    return K::Sphere_3(Point(v[0],v[1],v[2]),r*r);
}

K::Plane_3 plane(const Eigen::Vector4d& v)
{
    if (!v.allFinite() || v.head<3>().cwiseAbs().maxCoeff()==0.)
        throw std::invalid_argument("Expected a finite plane with nonzero normal");
    return K::Plane_3(v[0],v[1],v[2],v[3]);
}

K::Circle_3 circle(const CircleSpec& v)
{
    if (!v.allFinite() || v[3]<=0. || v.tail<3>().cwiseAbs().maxCoeff()==0.)
        throw std::invalid_argument("Expected finite circle center, positive radius and nonzero normal");
    const K::FT r(v[3]);
    return K::Circle_3(Point(v[0],v[1],v[2]),r*r,K::Vector_3(v[4],v[5],v[6]));
}

template<class P>
Eigen::Vector3d coordinates(const P& p)
{
    return {rounded(p.x()),rounded(p.y()),rounded(p.z())};
}

auto circle_row(const K::Circle_3& circle)
{
    const Eigen::Vector3d center=coordinates(circle.center());
    const double r=rounded(CGAL::make_sqrt(circle.squared_radius()));
    const auto n=circle.supporting_plane().orthogonal_vector();
    const std::array<K::FT,3> exact{n.x(),n.y(),n.z()};
    std::size_t k=0;
    for (std::size_t i=1;i<3;++i)
        if (CGAL::abs(exact[i])>CGAL::abs(exact[k])) k=i;
    if (exact[k]==K::FT(0) || r<=0.)
        throw std::runtime_error("Exact circle cannot be represented in float64");
    const K::FT x=exact[0]/exact[k], y=exact[1]/exact[k], z=exact[2]/exact[k];
    Eigen::Vector3d normal(rounded(x),rounded(y),rounded(z));
    normal.normalize();
    // 输出无向平面；统一令绝对值最大的分量为正。
    Eigen::Matrix<double,1,7> out;
    out << center.transpose(),r,normal.transpose();
    return out;
}

auto hits(std::vector<Hit>& values)
{
    std::sort(values.begin(),values.end(),[](const Hit& a,const Hit& b){
        return K().compare_xyz_3_object()(a.first,b.first)==CGAL::SMALLER;
    });
    compas::RowMatrixXd P(values.size(),3);
    Eigen::VectorXi M(values.size());
    for (std::size_t i=0;i<values.size();++i) {
        P.row(i)=coordinates(values[i].first);
        M[i]=static_cast<int>(values[i].second);
        if (i && P.row(i)==P.row(i-1))
            throw std::runtime_error("Distinct spherical intersection points collapse in float64 output");
    }
    return std::make_tuple(std::move(P),std::move(M));
}

template<class A,class B>
auto curved_hits(const A& a,const B& b)
{
    std::vector<typename CGAL::SK3_Intersection_traits<K,A,B>::type> output;
    CGAL::intersection(a,b,std::back_inserter(output));
    return output;
}

// 两球面及球面/平面的交点是有理点，直接使用球面核现有精确线性内核接口。
template<class Variant>
auto analytic(const Variant& value)
{
    compas::RowMatrixXd P(0,3), C(0,7);
    if (value) {
        if (const auto* p=std::get_if<Point>(&*value)) {
            P.resize(1,3);
            P.row(0)=coordinates(*p);
        } else if (const auto* c=std::get_if<K::Circle_3>(&*value)) {
            C.resize(1,7);
            C.row(0)=circle_row(*c);
        } else {
            // Sphere_3 仅出现在两球面相同的返回类型中。
            if constexpr (std::variant_size_v<typename Variant::value_type> == 3) {
                if (std::holds_alternative<K::Sphere_3>(*value))
                    return std::make_tuple(std::move(P),std::move(C),true);
            }
            throw std::runtime_error("Unexpected algebraic sphere intersection type");
        }
    }
    return std::make_tuple(std::move(P),std::move(C),false);
}

auto spheres(const Eigen::Vector4d& a,const Eigen::Vector4d& b)
{
    return analytic(CGAL::intersection(sphere(a),sphere(b)));
}

auto plane_sphere(const Eigen::Vector4d& p,const Eigen::Vector4d& s)
{
    auto [P,C,same]=analytic(CGAL::intersection(plane(p),sphere(s)));
    return std::make_tuple(std::move(P),std::move(C));
}

template<class Line>
auto line_hits(const Line& line,const K::Sphere_3& sphere)
{
    std::vector<Hit> values;
    // CGAL 6.2.1 的线段重载沿用直线-球面的变体，不单列 SK3 trait。
    std::vector<CGAL::SK3_Intersection_traits<K,K::Line_3,K::Sphere_3>::type> output;
    CGAL::intersection(line,sphere,std::back_inserter(output));
    for (const auto& result: output) {
        if (const auto* point=std::get_if<Hit>(&result)) values.push_back(*point);
        else throw std::runtime_error("Unexpected line-sphere intersection type");
    }
    return hits(values);
}

auto line_sphere(Rows rows,const Eigen::Vector4d& spec,bool segment)
{
    if (rows.rows()!=2 || rows.cols()!=3 || !rows.allFinite())
        throw std::invalid_argument("Expected two finite 3D points");
    const Point a(rows(0,0),rows(0,1),rows(0,2)), b(rows(1,0),rows(1,1),rows(1,2));
    if (a==b) throw std::invalid_argument("A line or segment requires distinct points");
    const K::Sphere_3 s=sphere(spec);
    if (segment) return line_hits(K::Line_arc_3(a,b),s);
    return line_hits(K::Line_3(a,b),s);
}

auto circle_sphere(const CircleSpec& c,const Eigen::Vector4d& s)
{
    std::vector<Hit> values;
    bool contained=false;
    for (const auto& result: curved_hits(circle(c),sphere(s))) {
        if (const auto* point=std::get_if<Hit>(&result)) values.push_back(*point);
        else if (std::holds_alternative<K::Circle_3>(result)) contained=true;
        else throw std::runtime_error("Unexpected circle-sphere intersection type");
    }
    auto [P,M]=hits(values);
    return std::make_tuple(std::move(P),std::move(M),contained);
}
}

NB_MODULE(_spherical_intersections,m)
{
    m.def("spheres",&spheres,"first"_a,"second"_a);
    m.def("plane_sphere",&plane_sphere,"plane"_a,"sphere"_a);
    m.def("line_sphere",&line_sphere,"line"_a,"sphere"_a,"segment"_a);
    m.def("circle_sphere",&circle_sphere,"circle"_a,"sphere"_a);
}
