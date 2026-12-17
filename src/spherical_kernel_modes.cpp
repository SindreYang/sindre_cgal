// 精确球面核扩展；代数交点保持原类型直到明确转换，不用离散折线代替弧。
#include "compas.h"
#include "exact_curve_inputs.h"
#include "exact_curve_rounding.h"
#include <CGAL/Exact_spherical_kernel_3.h>
#include <CGAL/Spherical_kernel_intersections.h>
#include <CGAL/global_functions_spherical_kernel_3.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <variant>

namespace {
using K=CGAL::Exact_spherical_kernel_3;
using Q=K::Circular_arc_point_3;
using P=K::Point_3;
using C=K::Circle_3;
using S=K::Sphere_3;
using A=K::Circular_arc_3;
using L=K::Plane_3;
using V=Eigen::Vector3d;
using D=compas::RowMatrixXd;
using R=Eigen::Ref<const D>;
using Hit=std::pair<Q,unsigned>;

P point(const V& p)
{
    if(!p.allFinite()) throw std::invalid_argument("Expected finite spatial coordinates");
    return P(p.x(),p.y(),p.z());
}
V coordinates(const Q& q)
{
    return {exact_curve::rounded<K::FT>(q.x()),exact_curve::rounded<K::FT>(q.y()),exact_curve::rounded<K::FT>(q.z())};
}
C circle(const V& p,double r,const V& n)
{
    if(!n.allFinite() || n.isZero(0.) || !std::isfinite(r) || !(r>0.))
        throw std::invalid_argument("A circle requires a positive radius and nonzero supporting-plane normal");
    const K::FT radius(r);
    return C(point(p),radius*radius,K::Vector_3(n.x(),n.y(),n.z()));
}
S sphere(const V& p,double r)
{
    if(!std::isfinite(r) || !(r>0.)) throw std::invalid_argument("Sphere radius must be positive and finite");
    const K::FT radius(r);
    return S(point(p),radius*radius);
}
L plane(const Eigen::Vector4d& f)
{
    if(!f.allFinite() || f.head<3>().isZero(0.)) throw std::invalid_argument("A plane requires a finite nonzero normal");
    return L(f(0),f(1),f(2),f(3));
}
A arc(R points)
{
    if(points.rows()!=3 || points.cols()!=3 || !points.allFinite())
        throw std::invalid_argument("Expected finite start, middle and end in 3D");
    const auto p=point(points.row(0).transpose()),m=point(points.row(1).transpose()),q=point(points.row(2).transpose());
    if(K{}.collinear_3_object()(p,m,q)) throw std::invalid_argument("Circular arc points are collinear");
    const C c(p,m,q);
    A candidate(c,Q(p),Q(q));
    return K{}.has_on_3_object()(candidate,Q(m))?candidate:A(c,Q(q),Q(p));
}

template<class Data>
nb::list convert(const Data& data)
{
    nb::list out;
    for(const auto& result:data) std::visit([&](const auto& x){
        using T=std::remove_cvref_t<decltype(x)>;
        if constexpr(std::is_same_v<T,Hit>) out.append(nb::make_tuple(nb::str("point"),nb::cast(x.first),x.second));
        else if constexpr(std::is_same_v<T,C>) out.append(nb::make_tuple(nb::str("circle"),nb::cast(x),0));
        else if constexpr(std::is_same_v<T,A>) out.append(nb::make_tuple(nb::str("arc"),nb::cast(x),0));
        else if constexpr(std::is_same_v<T,L>) out.append(nb::make_tuple(nb::str("plane"),nb::cast(x),0));
        else if constexpr(std::is_same_v<T,S>) out.append(nb::make_tuple(nb::str("sphere"),nb::cast(x),0));
        else throw std::runtime_error("Unexpected CGAL spherical intersection result");
    },result);
    return out;
}
template<class F,class G>
auto meet(const F& f,const G& g)
{
    std::vector<typename CGAL::SK3_Intersection_traits<K,F,G>::type> out;
    CGAL::intersection(f,g,std::back_inserter(out));
    return convert(out);
}
template<class F,class G,class H>
auto triple(const F& f,const G& g,const H& h)
{
    std::vector<typename CGAL::SK3_Intersection_traits<K,F,G,H>::type> out;
    CGAL::intersection(f,g,h,std::back_inserter(out));
    return convert(out);
}

int classify(const C& c,const S& s)
{
    if(!K{}.has_on_3_object()(s,c))
        throw std::invalid_argument("Circle is not exactly on the selected reference sphere");
    return static_cast<int>(CGAL::SphericalFunctors::classify_circle_3<K>(c,s));
}
std::pair<Q,Q> extrema(const C& c,int axis)
{
    // 当该坐标沿圆恒定时，任意点是极值。选另一个轴的原生极点。
    const auto v=c.supporting_plane().orthogonal_vector();
    if(axis<0 || axis>2) throw std::invalid_argument("Spatial coordinate axis must be 0, 1 or 2");
    const K::FT n[3]={v.x(),v.y(),v.z()};
    if(n[(axis+1)%3]==K::FT(0) && n[(axis+2)%3]==K::FT(0)) axis=(axis+1)%3;
    if(axis==0) return {Q(CGAL::x_extremal_point(c,true)),Q(CGAL::x_extremal_point(c,false))};
    if(axis==1) return {Q(CGAL::y_extremal_point(c,true)),Q(CGAL::y_extremal_point(c,false))};
    return {Q(CGAL::z_extremal_point(c,true)),Q(CGAL::z_extremal_point(c,false))};
}
std::pair<Q,Q> theta_extrema(const C& c,const S& s)
{
    if(classify(c,s)!=CGAL::NORMAL) throw std::invalid_argument("Theta extremes require a normal, nonpolar circle");
    return {CGAL::theta_extremal_point(c,s,true),CGAL::theta_extremal_point(c,s,false)};
}

bool pole(const Q& q,const S& s)
{
    return q.x()==s.center().x() && q.y()==s.center().y();
}
void check_theta(const Q& q,const S& s)
{
    if(!K{}.has_on_3_object()(s,q) || pole(q,s))
        throw std::invalid_argument("Theta needs a point exactly on the sphere and away from either pole");
}
bool monotone(const A& a,const S& s)
{
    if(classify(a.supporting_circle(),s)==CGAL::BIPOLAR)
        throw std::invalid_argument("Theta monotonicity is not defined here for bipolar circles");
    return K{}.is_theta_monotone_3_object(s)(a);
}

template<class Curve>
std::vector<A> pieces(const Curve& a,const S& s)
{
    if constexpr (std::is_same_v<Curve,C>) {
        if(classify(a,s)==CGAL::BIPOLAR)
            throw std::invalid_argument("Native theta decomposition excludes bipolar circles");
    } else (void)monotone(a,s);
    std::vector<A> out;
    K{}.make_theta_monotone_3_object(s)(a,std::back_inserter(out));
    return out;
}

std::pair<A,A> split(const A& a,const Q& p)
{
    if(!K{}.has_on_3_object()(a,p) || p==a.source() || p==a.target())
        throw std::invalid_argument("Split point must lie inside the exact circular arc");
    A u,v;
    K{}.split_3_object()(a,p,u,v);
    return {u,v};
}

CGAL::Sign theta_direction(const A& a,const Q& p,const S& s,bool into_source=false)
{
    const auto c=a.supporting_circle().center(),o=s.center();
    auto n=a.supporting_plane().orthogonal_vector();
    // 与 CGAL 圆弧方向一致：规范法向的第一个非零分量为正。
    if(n.x()<K::FT(0) || (n.x()==K::FT(0) &&
       (n.y()<K::FT(0) || (n.y()==K::FT(0) && n.z()<K::FT(0))))) n=-n;
    using T=K::Root_of_2;
    const T px=p.x()-c.x(),py=p.y()-c.y(),pz=p.z()-c.z();
    const T tx=n.y()*pz-n.z()*py,ty=n.z()*px-n.x()*pz;
    const T rx=p.x()-o.x(),ry=p.y()-o.y();
    const auto first=CGAL::sign(rx*ty-ry*tx);
    if(first!=CGAL::ZERO || !into_source) return first;
    // θ 极点的一阶导数为零。沿有向弧进入起点时，
    // 经角导数的分子之导数为 |n|² (p−o) × (c−o) 的 z 分量。
    return CGAL::sign(rx*(c.y()-o.y())-ry*(c.x()-o.x()));
}
void check_meridian(const Q& p,const A& a,const S& s)
{
    check_theta(p,s);
    if(!monotone(a,s) || pole(a.source(),s) || pole(a.target(),s))
        throw std::invalid_argument("Z comparison requires a theta-monotone arc with nonpolar endpoints");
    if(a.is_full()) return;
    auto compare=K{}.compare_theta_3_object(s);
    const auto sa=compare(p,a.source()),sb=compare(p,a.target());
    if(sa==CGAL::EQUAL || sb==CGAL::EQUAL) return;
    const auto sign=theta_direction(a,a.source(),s,true);
    if(sign==CGAL::ZERO) throw std::invalid_argument("A strict arc meridian interval cannot be established");
    const auto st=compare(a.source(),a.target());
    const bool has=sign==CGAL::POSITIVE?
        (st==CGAL::SMALLER?(sa==CGAL::LARGER && sb==CGAL::SMALLER):(sa==CGAL::LARGER || sb==CGAL::SMALLER)):
        (st==CGAL::LARGER?(sb==CGAL::LARGER && sa==CGAL::SMALLER):(sb==CGAL::LARGER || sa==CGAL::SMALLER));
    if(!has) throw std::invalid_argument("Point meridian is outside the arc");
}
int z_at_theta(const Q& p,const A& a,const S& s)
{
    check_meridian(p,a,s);
    const auto order=K{}.compare_z_at_theta_3_object(s)(p,a);
    const auto& c=a.supporting_circle();
    // CGAL 的支撑平面零号不区分上下支；同经线上的另一支不是相等。
    if(order==CGAL::EQUAL && classify(c,s)==CGAL::NORMAL &&
       K{}.has_on_3_object()(c,p) && !K{}.has_on_3_object()(a,p))
        return static_cast<int>(CGAL::compare(p.z(),CGAL::SphericalFunctors::extremal_points_z_coordinate<K>(c,s)));
    return static_cast<int>(order);
}
void right_operand(const A& a,const Q& p,const S& s,bool left)
{
    if(!monotone(a,s) || !K{}.has_on_3_object()(a,p))
        throw std::invalid_argument("Local Z comparison requires a common point on both theta-monotone arcs");
    if(classify(a.supporting_circle(),s)==CGAL::NORMAL &&
       p.z()==CGAL::SphericalFunctors::extremal_points_z_coordinate<K>(a.supporting_circle(),s))
        throw std::invalid_argument("Local Z comparison excludes theta extrema");
    if(!a.is_full() && (p==a.source() || p==a.target())) {
        auto direction=theta_direction(a,p,s);
        if(p==a.target()) direction=CGAL::opposite(direction);
        if(direction!=(left?CGAL::NEGATIVE:CGAL::POSITIVE))
            throw std::invalid_argument("The arc does not extend on the requested meridian side");
    }
}
int z_to_right(const A& a,const A& b,const Q& p,const S& s,bool left)
{
    check_theta(p,s);
    right_operand(a,p,s,left);
    right_operand(b,p,s,left);
    return static_cast<int>(K{}.compare_z_to_right_3_object(s)(a,b,p,left));
}
} // namespace

NB_MODULE(_spherical_kernel_modes,m)
{
    nb::class_<Q>(m,"SphericalPoint3")
        .def_static("from_coordinates",[](nb::handle p){return Q(point(exact_curve::numeric_rows<V>(p)));})
        .def("get_coordinates",&coordinates)
        .def("compare",[](const Q& a,const Q& b,int axis){
            auto k=K{};
            switch(axis) {
                case -1: return static_cast<int>(k.compare_xyz_3_object()(a,b));
                case 0:  return static_cast<int>(k.compare_x_3_object()(a,b));
                case 1:  return static_cast<int>(k.compare_y_3_object()(a,b));
                case 2:  return static_cast<int>(k.compare_z_3_object()(a,b));
                default: throw std::invalid_argument("Axis must be -1, 0, 1 or 2");
            }
        });
    nb::class_<S>(m,"Sphere3")
        .def_static("from_center",[](nb::handle p,double r){return sphere(exact_curve::numeric_rows<V>(p),r);})
        .def("has_on",[](const S& s,const Q& p){return bool(K{}.has_on_3_object()(s,p));})
        .def("bounded_side",[](const S& s,const Q& p){return static_cast<int>(K{}.bounded_side_3_object()(s,p));});
    nb::class_<L>(m,"Plane3").def_static("from_equation",[](nb::handle f){return plane(exact_curve::numeric_rows<Eigen::Vector4d>(f));});
    nb::class_<C>(m,"Circle3")
        .def_static("from_center",[](nb::handle p,double r,nb::handle n){
            return circle(exact_curve::numeric_rows<V>(p),r,exact_curve::numeric_rows<V>(n));
        })
        .def("get_extrema",&extrema)
        .def("get_theta_extrema",&theta_extrema)
        .def("classify",&classify)
        .def("theta_monotone",&pieces<C>)
        .def("has_on",[](const C& c,const Q& p){return bool(K{}.has_on_3_object()(c,p));})
        .def("bounded_side",[](const C& c,const Q& p){
            if(!K{}.has_on_3_object()(c.supporting_plane(),p)) throw std::invalid_argument("Circle bounded side requires its supporting plane");
            return static_cast<int>(K{}.bounded_side_3_object()(c,p));
        });
    nb::class_<A>(m,"CircularArc3")
        .def_static("from_points",[](nb::handle rows){return arc(exact_curve::numeric_rows<D>(rows));})
        .def_static("from_circle",[](const C& c,const Q& p,const Q& q){
            if(p==q || !K{}.has_on_3_object()(c,p) || !K{}.has_on_3_object()(c,q))
                throw std::invalid_argument("Arc endpoints must be distinct exact points on the supporting circle");
            return A(c,p,q);
        })
        .def_static("full_circle",[](const C& c){return A(c);})
        .def("get_endpoints",[](const A& a){return std::make_pair(a.source(),a.target());})
        .def("get_circle",[](const A& a){return a.supporting_circle();})
        .def("has_on",[](const A& a,const Q& p){return bool(K{}.has_on_3_object()(a,p));})
        .def("is_theta_monotone",&monotone)
        .def("theta_monotone",&pieces<A>)
        .def("split",&split);
    m.def("meet_circles",&meet<C,C>);
    m.def("meet_circle_plane",&meet<C,L>);
    m.def("meet_circle_sphere",&meet<C,S>);
    m.def("meet_arcs",&meet<A,A>);
    m.def("meet_arc_plane",&meet<A,L>);
    m.def("meet_spheres",&triple<S,S,S>);
    m.def("meet_spheres_plane",&triple<S,S,L>);
    m.def("meet_sphere_planes",&triple<S,L,L>);
    m.def("compare_theta",[](const Q& p,const Q& q,const S& s){
        check_theta(p,s);check_theta(q,s);
        return static_cast<int>(K{}.compare_theta_3_object(s)(p,q));
    });
    m.def("compare_z_at_theta",&z_at_theta);
    m.def("compare_z_to_right",&z_to_right);
}
