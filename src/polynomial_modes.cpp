// CGAL 原生多元多项式的构造、精确取值、部分代入、变换与除法。
#include "polynomial_modes_contract.h"
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

namespace nb=nanobind;
namespace {
using namespace poly_modes;

Terms construct(int d,const Terms& coefficients)
{
    return dimension(d,[&]<class D>() {return write(read<D>(coefficients));});
}

Ratio coefficient(int d,const Terms& p,const std::vector<int>& exponents)
{
    exponent(exponents,d);
    return dimension(d,[&]<class D>() {
        auto q=read<D>(p);
        return encoded(typename PT<D>::Get_innermost_coefficient{}(q,CGAL::Exponent_vector(exponents)));
    });
}

int degree(int d,const Terms& p,int axis)
{
    if(axis!=-1) check_axis(axis,d);
    return dimension(d,[&]<class D>() {
        const auto q=read<D>(p);
        if(CGAL::is_zero(q)) return -1;
        return axis==-1?typename PT<D>::Total_degree{}(q):typename PT<D>::Degree{}(q,axis);
    });
}

Terms permute(int d,const Terms& p,const std::vector<int>& axes)
{
    if(axes.size()!=static_cast<std::size_t>(d)) throw std::invalid_argument("Invalid variable permutation");
    std::vector<int> seen(d);
    for(int a:axes) {
        check_axis(a,d);
        if(seen[a]++) throw std::invalid_argument("Repeated variable in a permutation");
    }
    return dimension(d,[&]<class D>() {return write(typename PT<D>::Permute{}(read<D>(p),axes.begin(),axes.end()));});
}

Ratio evaluate(int d,const Terms& raw,const Coeffs& values,bool homogeneous)
{
    if(values.size()!=static_cast<std::size_t>(d+(homogeneous?1:0)))
        throw std::invalid_argument("Wrong number of polynomial variables");
    std::vector<Q> coords;
    for(const auto& r:values) coords.push_back(number(r));
    return dimension(d,[&]<class D>() {
        const auto p=read<D>(raw);
        if(CGAL::is_zero(p)) return encoded(Q(0));
        if(homogeneous) return encoded(typename PT<D>::Substitute_homogeneous{}(p,coords.begin(),coords.end()));
        return encoded(typename PT<D>::Substitute{}(p,coords.begin(),coords.end()));
    });
}

Terms substitute(int d,const Terms& raw,int axis,const Ratio& value)
{
    check_axis(axis,d);
    const auto x=number(value);
    return dimension(d,[&]<class D>() {
        auto p=read<D>(raw);
        // 调整原生变量顺序再只代入最外变量；结果指数换回原轴号。
        if(axis!=d-1) p=typename PT<D>::Move{}(p,axis,d-1);
        using C=typename PT<D>::Coefficient_type;
        auto out=write(typename PT<D>::Evaluate{}(p,C(x)));
        for(auto& [power,unused]:out) power.insert(power.begin()+axis,0);
        return out;
    });
}

Terms transform(int d,const Terms& raw,int axis,int mode,const Ratio& value,int shift)
{
    check_axis(axis,d);
    const auto x=number(value);
    return dimension(d,[&]<class D>() {
        const auto p=read<D>(raw);
        if(CGAL::is_zero(p)) return Terms{};
        D out(p);
        if(mode==0) out=typename PT<D>::Translate{}(p,x,axis);
        else if(mode==1) out=typename PT<D>::Scale{}(p,x,axis);
        else if(mode==2) out=typename PT<D>::Invert{}(p,axis);
        else if(mode==3) {
            if(shift<0 || shift>64 || typename PT<D>::Total_degree{}(p)+shift>64)
                throw std::invalid_argument("Invalid nonnegative exponent shift");
            out=typename PT<D>::Shift{}(p,shift,axis);
        } else throw std::invalid_argument("Unknown polynomial transform");
        return write(out);
    });
}

using Division=std::tuple<Terms,Terms,Terms>;
Division divide(int d,const Terms& f,const Terms& g,bool pseudo)
{
    return dimension(d,[&]<class D>() {
        using C=typename PT<D>::Coefficient_type;
        const auto a=read<D>(f),b=read<D>(g);
        if(CGAL::is_zero(b)) throw std::invalid_argument("Zero polynomial divisor");
        if(CGAL::is_zero(a)) return Division{{},{},write(C(1))};
        D quotient,remainder;
        C multiplier;
        typename PT<D>::Pseudo_division{}(a,b,quotient,remainder,multiplier);
        if(quotient*b+remainder!=a*D(multiplier))
            throw std::runtime_error("CGAL native pseudo-division did not reconstruct the original polynomial");
        if(pseudo) return Division{write(quotient),write(remainder),write(multiplier)};
        if(!CGAL::is_zero(remainder)) throw std::invalid_argument("Not an exact integral polynomial division");
        const auto out=CGAL::integral_division(a,b);
        if(out*b!=a) throw std::runtime_error("CGAL native integral quotient did not reconstruct the input");
        return Division{write(out),{},write(C(1))};
    });
}

Terms content(int d,const Terms& raw,int axis)
{
    check_axis(axis,d);
    return dimension(d,[&]<class D>() {
        auto p=read<D>(raw);
        if(axis!=d-1) p=typename PT<D>::Move{}(p,axis,d-1);
        return write(typename PT<D>::Univariate_content_up_to_constant_factor{}(p));
    });
}
} // namespace

void bind_polynomial_elimination(nb::module_& m);
NB_MODULE(_polynomial_modes,m)
{
    m.def("construct",&construct);
    m.def("coefficient",&coefficient);
    m.def("degree",&degree);
    m.def("permute",&permute);
    m.def("evaluate",&evaluate);
    m.def("substitute",&substitute);
    m.def("transform",&transform);
    m.def("divide",&divide);
    m.def("content",&content);
    bind_polynomial_elimination(m);
}
