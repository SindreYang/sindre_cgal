// 保留可重复传回 CGAL 的精确圆、弧、线段和代数交点。
#include "compas.h"
#include "exact_curve_inputs.h"
#include "exact_curve_rounding.h"
#include <CGAL/Exact_circular_kernel_2.h>
#include <CGAL/Circular_kernel_intersections.h>
#include <CGAL/global_functions_circular_kernel_2.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <variant>

namespace {
using K=CGAL::Exact_circular_kernel_2;
using D=compas::RowMatrixXd;
using R=Eigen::Ref<const D>;
using V=Eigen::Vector2d;
using P=K::Point_2;
using Q=K::Circular_arc_point_2;
using C=K::Circle_2;
using A=K::Circular_arc_2;
using S=K::Line_arc_2;
using L=K::Line_2;
using Hit=std::pair<Q,unsigned>;

P point(const V& p)
{
    if(!p.allFinite()) throw std::invalid_argument("A point must have finite planar coordinates");
    return P(p.x(),p.y());
}
V coords(const Q& p)
{
    return {exact_curve::rounded<K::FT>(p.x()),exact_curve::rounded<K::FT>(p.y())};
}
std::pair<P,P> distinct(R rows)
{
    if(rows.rows()!=2 || rows.cols()!=2 || !rows.allFinite())
        throw std::invalid_argument("Expected two finite planar endpoints");
    const P p(rows(0,0),rows(0,1)),q(rows(1,0),rows(1,1));
    if(p==q) throw std::invalid_argument("A line needs two distinct endpoints");
    return {p,q};
}
A arc(R rows)
{
    if(rows.rows()!=3 || rows.cols()!=2 || !rows.allFinite())
        throw std::invalid_argument("Expected planar start, middle and end");
    P p(rows(0,0),rows(0,1)),m(rows(1,0),rows(1,1)),q(rows(2,0),rows(2,1));
    const auto orient=K{}.orientation_2_object()(p,m,q);
    if(orient==CGAL::COLLINEAR) throw std::invalid_argument("Circular arc input is collinear");
    if(orient==CGAL::CLOCKWISE) std::swap(p,q);
    return A(p,m,q);
}

template<class U,class W>
nb::list meet(const U& u,const W& w)
{
    using Variant=typename CGAL::CK2_Intersection_traits<K,U,W>::type;
    std::vector<Variant> r;
    CGAL::intersection(u,w,std::back_inserter(r));
    nb::list out;
    for(const auto& v:r) {
        std::visit([&](const auto& x){
            using X=std::remove_cvref_t<decltype(x)>;
            if constexpr(std::is_same_v<X,Hit>) out.append(nb::make_tuple(nb::str("point"),nb::cast(x.first),x.second));
            else if constexpr(std::is_same_v<X,A>) out.append(nb::make_tuple(nb::str("arc"),nb::cast(x),0));
            else if constexpr(std::is_same_v<X,S>) out.append(nb::make_tuple(nb::str("line_arc"),nb::cast(x),0));
            else if constexpr(std::is_same_v<X,C>) out.append(nb::make_tuple(nb::str("circle"),nb::cast(x),0));
            else throw std::runtime_error("Unexpected native circular intersection type");
        },v);
    }
    return out;
}

std::pair<A,A> split(const A& a,const Q& p)
{
    if(!K{}.has_on_2_object()(a,p) || p==a.source() || p==a.target())
        throw std::invalid_argument("Split point must lie in the exact arc interior");
    A l,r;
    K{}.split_2_object()(a,p,l,r);
    return {l,r};
}

std::vector<A> monotone(const A& p,bool both)
{
    std::vector<A> out;
    if(both) K{}.make_xy_monotone_2_object()(p,std::back_inserter(out));
    else K{}.make_x_monotone_2_object()(p,std::back_inserter(out));
    return out;
}

auto extrema(const C& circle,int axis)
{
    if(axis==0) return std::make_pair(Q(CGAL::x_extremal_point(circle,true)),Q(CGAL::x_extremal_point(circle,false)));
    if(axis==1) return std::make_pair(Q(CGAL::y_extremal_point(circle,true)),Q(CGAL::y_extremal_point(circle,false)));
    throw std::invalid_argument("A planar coordinate axis must be 0 or 1");
}

int y_at_x(const Q& p,const A& a)
{
    if(!a.is_x_monotone() || !K{}.in_x_range_2_object()(a,p))
        throw std::invalid_argument("Y comparison needs an x-monotone arc and an in-range point");
    return static_cast<int>(K{}.compare_y_at_x_2_object()(p,a));
}

int y_to_right(const A& a,const A& b,const Q& p)
{
    auto k=K{};
    const auto compare=k.compare_x_2_object();
    if(!a.is_x_monotone() || !b.is_x_monotone() || !k.has_on_2_object()(a,p) || !k.has_on_2_object()(b,p)
       || compare(p,a.right())!=CGAL::SMALLER || compare(p,b.right())!=CGAL::SMALLER)
        throw std::invalid_argument("Local Y comparison requires a common exact point with both arcs extending right");
    return static_cast<int>(k.compare_y_to_right_2_object()(a,b,p));
}
} // namespace

NB_MODULE(_circular_kernel_modes,m)
{
    nb::class_<Q>(m,"CircularPoint2")
        .def_static("from_coordinates",[](nb::handle p){return Q(point(exact_curve::numeric_rows<V>(p)));})
        .def("get_coordinates",&coords)
        .def("compare",[](const Q& a,const Q& b){return static_cast<int>(K{}.compare_xy_2_object()(a,b));});
    nb::class_<C>(m,"Circle2")
        .def_static("from_center",[](nb::handle p,double r) {
            if(!std::isfinite(r)||r<=0.) throw std::invalid_argument("Circle radius must be positive and finite");
            const K::FT a(r);
            return C(point(exact_curve::numeric_rows<V>(p)),a*a);
        })
        .def("get_extrema",&extrema);
    nb::class_<L>(m,"Line2").def_static("from_points",[](nb::handle rows){auto [p,q]=distinct(exact_curve::numeric_rows<D>(rows));return L(p,q);});
    nb::class_<S>(m,"LineArc2")
        .def_static("from_points",[](nb::handle rows){auto [p,q]=distinct(exact_curve::numeric_rows<D>(rows));return S(p,q);})
        .def("get_endpoints",[](const S& s){return std::make_pair(s.source(),s.target());});
    nb::class_<A>(m,"CircularArc2")
        .def_static("from_points",[](nb::handle rows){return arc(exact_curve::numeric_rows<D>(rows));})
        .def_static("full_circle",[](const C& c){return A(c);})
        .def_static("from_circle",[](const C& c,const Q& s,const Q& t){
            if(s==t || !K{}.has_on_2_object()(c,s) || !K{}.has_on_2_object()(c,t))
                throw std::invalid_argument("Arc endpoints must be distinct points on the supporting circle");
            return A(c,s,t);
        })
        .def("get_endpoints",[](const A& a){return std::make_pair(a.source(),a.target());})
        .def("is_x_monotone",[](const A& a){return a.is_x_monotone();})
        .def("is_y_monotone",[](const A& a){return a.is_y_monotone();})
        .def("has_on",[](const A& a,const Q& p){return bool(K{}.has_on_2_object()(a,p));})
        .def("overlaps",[](const A& a,const A& b){return bool(K{}.do_overlap_2_object()(a,b));})
        .def("split",&split)
        .def("monotone",&monotone)
        .def("in_x_range",[](const A& a,const Q& p){
            if(!a.is_x_monotone()) throw std::invalid_argument("X range requires an x-monotone arc");
            return bool(K{}.in_x_range_2_object()(a,p));
        });
    m.def("meet_segments",&meet<S,S>);
    m.def("meet_arc_circle",&meet<A,C>);
    m.def("meet_arc_line",&meet<A,L>);
    m.def("meet_arc_segment",&meet<A,S>);
    m.def("meet_segment_circle",&meet<S,C>);
    m.def("meet_segment_line",&meet<S,L>);
    m.def("compare_y_at_x",&y_at_x);
    m.def("compare_y_to_right",&y_to_right);
}
