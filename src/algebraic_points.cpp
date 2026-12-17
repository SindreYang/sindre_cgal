// 二元有限代数方程组的真实 CGAL 代数点，计算与输出均保留有理结构。
#include "algebraic_root_state.h"
#include <CGAL/Algebraic_kernel_d_2.h>
#include <CGAL/Exponent_vector.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <map>

namespace nb=nanobind;
namespace {
using namespace exact_polynomial;
using algebraic_root_state::Root;
using AK2=CGAL::Algebraic_kernel_d_2<Q>;
using P2=AK2::Polynomial_2;
using Terms=std::vector<std::pair<std::vector<int>,Ratio>>;
struct Point { AK2::Algebraic_real_2 value; };

AK2& kernel()
{
    // 原生曲线分析持有内核服务；保持同一进程内服务对象存活。
    // 当前 CPython 3.12 入口持 GIL，不允许并发修改 CGAL 共享缓存。
    static AK2 ak;
    return ak;
}

P2 polynomial(const Terms& input)
{
    if(input.size()>180) throw std::invalid_argument("Too many bivariate algebraic terms");
    std::map<std::pair<int,int>,Q> merged;
    for(const auto& [expo,c]:input) {
        if(expo.size()!=2 || expo[0]<0 || expo[1]<0 || expo[0]>12 || expo[1]>12 || expo[0]+expo[1]>12)
            throw std::invalid_argument("An algebraic point uses bivariate polynomials of total degree at most 12");
        merged[{expo[0],expo[1]}]+=number(c);
    }
    std::vector<std::pair<CGAL::Exponent_vector,Q>> terms;
    for(const auto& [e,c]:merged) if(c!=Q(0)) terms.emplace_back(CGAL::Exponent_vector(e.first,e.second),c);
    if(terms.empty()) return P2(P(Q(0)));
    return AK2::Polynomial_traits_2::Construct_polynomial{}(terms.begin(),terms.end());
}

auto solve(const Terms& a,const Terms& b)
{
    auto& ak=kernel();
    const P2 f=polynomial(a),g=polynomial(b);
    using PT=AK2::Polynomial_traits_2;
    const bool fzero=CGAL::is_zero(f),gzero=CGAL::is_zero(g);
    using Result=std::vector<std::pair<Point,int>>;
    if((!fzero && PT::Total_degree{}(f)==0) || (!gzero && PT::Total_degree{}(g)==0)) return Result{};
    if(fzero || gzero || !ak.has_finite_number_of_intersections_2_object()(f,g))
        throw std::invalid_argument("A finite algebraic system cannot contain a zero equation or a common factor");
    std::vector<std::pair<AK2::Algebraic_real_2,int>> data;
    ak.solve_2_object()(f,g,std::back_inserter(data));
    Result out;
    out.reserve(data.size());
    for(const auto& [p,m]:data) {
        if(!ak.is_zero_at_2_object()(f,p) || !ak.is_zero_at_2_object()(g,p))
            throw std::runtime_error("CGAL returned a point outside the exact algebraic system");
        out.push_back({{p},m});
    }
    return out;
}

Root coordinate(const Point& p,int axis)
{
    if(axis!=0 && axis!=1) throw std::invalid_argument("Expected an x or y axis");
    auto& ak=kernel();
    return {axis==0?ak.compute_x_2_object()(p.value):ak.compute_y_2_object()(p.value)};
}

auto approximate(const Point& p,int bits)
{
    if(bits<0 || bits>1024) throw std::invalid_argument("Precision must be between 0 and 1024 binary bits");
    auto& ak=kernel();
    return std::make_pair(interval(ak.approximate_absolute_x_2_object()(p.value,bits)),
                          interval(ak.approximate_absolute_y_2_object()(p.value,bits)));
}

auto coordinate_polynomial(const Point& p,int axis)
{
    auto& ak=kernel();
    if(axis!=0 && axis!=1) throw std::invalid_argument("Expected an x or y axis");
    const auto raw=axis==0?ak.compute_polynomial_x_2_object()(p.value):ak.compute_polynomial_y_2_object()(p.value);
    return coefficients(ak.make_square_free_1_object()(raw));
}
} // namespace

void bind_algebraic_points(nb::module_& m)
{
    nb::class_<Point>(m,"Point2")
        .def_static("from_roots",[](const Root& x,const Root& y) {
            return Point{kernel().construct_algebraic_real_2_object()(x.value,y.value)};
        })
        .def("coordinate",&coordinate)
        .def("coordinate_polynomial",&coordinate_polynomial)
        .def("compare",[](const Point& a,const Point& b){
            return static_cast<int>(kernel().compare_xy_2_object()(a.value,b.value));
        })
        .def("approximate",&approximate)
        .def("sign_at",[](const Point& a,const Terms& t){
            const auto p=polynomial(t);
            if(CGAL::is_zero(p)) return 0;
            return static_cast<int>(kernel().sign_at_2_object()(p,a.value));
        })
        .def("is_zero_at",[](const Point& a,const Terms& t){
            const auto p=polynomial(t);
            return CGAL::is_zero(p) || kernel().is_zero_at_2_object()(p,a.value);
        });
    m.def("solve_2",&solve);
}
