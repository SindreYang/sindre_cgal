// 原生 CGAL 一元代数实根对象，Python 接口维持精确隔离/判号。
#include "algebraic_root_state.h"
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <iterator>

namespace nb=nanobind;
namespace {
using namespace exact_polynomial;
using namespace algebraic_root_state;

auto check_nonzero(const Coeffs& c)
{
    auto p=poly_1(c);
    if(CGAL::is_zero(p)) throw std::invalid_argument("The zero polynomial has infinitely many roots");
    return p;
}

int count(const Coeffs& c)
{
    const auto p=check_nonzero(c);
    return static_cast<int>(AK{}.number_of_solutions_1_object()(p));
}

Root from_index(const Coeffs& c,int id)
{
    const auto p=check_nonzero(c);
    if(id<0) throw std::out_of_range("Exact real root index is out of range");
    // CGAL 的按序构造重载假定输入多项式平方自由。
    // 用保留重数的原生求解器统一生成不同实根，再检查实际结果数组。
    std::vector<std::pair<AK::Algebraic_real_1,AK::Multiplicity_type>> solutions;
    AK{}.solve_1_object()(p,std::back_inserter(solutions));
    const auto i=static_cast<std::size_t>(id);
    if(i>=solutions.size()) throw std::out_of_range("Exact real root index is out of range");
    return {solutions[i].first};
}

Root from_interval(const Coeffs& c,const Ratio& l,const Ratio& r)
{
    AK ak;
    auto p=ak.make_square_free_1_object()(check_nonzero(c));
    const auto low=number(l),high=number(r);
    if(!(low<high) || p.evaluate(low)==Q(0) || p.evaluate(high)==Q(0))
        throw std::invalid_argument("Strict isolating interval endpoints required");
    std::vector<AK::Algebraic_real_1> roots;
    ak.solve_1_object()(p,true,std::back_inserter(roots));
    int found=0;
    for(const auto& value:roots) if(value.compare(low)==CGAL::LARGER && value.compare(high)==CGAL::SMALLER) ++found;
    if(found!=1) throw std::invalid_argument("The interval must strictly isolate a single distinct root");
    return {ak.construct_algebraic_real_1_object()(p,low,high)};
}

auto approximation(const Root& root,int bits,bool relative)
{
    if(bits<0 || bits>1024) throw std::invalid_argument("Precision must be between 0 and 1024 binary bits");
    AK ak;
    return relative?interval(ak.approximate_relative_1_object()(root.value,bits))
                   :interval(ak.approximate_absolute_1_object()(root.value,bits));
}
} // namespace

void bind_algebraic_points(nb::module_& m);

NB_MODULE(_algebraic_root_state,m)
{
    nb::class_<Root>(m,"Root")
        .def_static("from_index",&from_index)
        .def_static("from_interval",&from_interval)
        .def("compare",[](const Root& a,const Root& b){return static_cast<int>(AK{}.compare_1_object()(a.value,b.value));})
        .def("approximate",&approximation)
        .def("isolate_against",[](const Root& a,const Coeffs& c) {return interval(AK{}.isolate_1_object()(a.value,check_nonzero(c)));})
        .def("between",[](const Root& a,const Root& b) {
            if(AK{}.compare_1_object()(a.value,b.value)!=CGAL::SMALLER)
                throw std::invalid_argument("A separating rational requires strictly increasing roots");
            return encoded(Q(AK{}.bound_between_1_object()(a.value,b.value)));
        })
        .def("polynomial",[](const Root& a){return coefficients(AK{}.compute_polynomial_1_object()(a.value));})
        .def("sign_at",[](const Root& a,const Coeffs& c) {return static_cast<int>(AK{}.sign_at_1_object()(poly_1(c),a.value));})
        .def("is_zero_at",[](const Root& a,const Coeffs& c){return AK{}.is_zero_at_1_object()(poly_1(c),a.value);});
    m.def("count",&count);
    bind_algebraic_points(m);
}
