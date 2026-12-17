// 直接绑定 CGAL 子结式和 Sturm–Habicht 的序列、主系数和协因子。
#include "polynomial_modes_contract.h"
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

namespace nb=nanobind;
namespace {
using namespace poly_modes;
using Output=std::tuple<Sequence,Sequence,Sequence>;

template<class D>
D eliminated(const Terms& raw,int axis)
{
    auto p=read<D>(raw);
    if(CGAL::is_zero(p) || typename PT<D>::Total_degree{}(p)>16)
        throw std::invalid_argument("Elimination requires a nonzero polynomial of total degree at most 16");
    if(axis!=dims<D>-1) p=typename PT<D>::Move{}(p,axis,dims<D>-1);
    if(typename PT<D>::Degree{}(p)==0)
        throw std::invalid_argument("A native elimination sequence needs positive degree in the elimination variable");
    return p;
}

template<class D>
Output subresultants(const Terms& a,const Terms& b,int axis,int mode)
{
    using C=typename PT<D>::Coefficient_type;
    const auto p=eliminated<D>(a,axis),q=eliminated<D>(b,axis);
    using PTD=PT<D>;
    std::vector<D> s,left,right;
    if(mode==0) typename PTD::Polynomial_subresultants{}(p,q,std::back_inserter(s));
    else if(mode==1) typename PTD::Polynomial_subresultants_with_cofactors{}(p,q,std::back_inserter(s),std::back_inserter(left),std::back_inserter(right));
    else if(mode==2) {
        std::vector<C> principal;
        typename PTD::Principal_subresultants{}(p,q,std::back_inserter(principal));
        return {sequence(principal),{},{}};
    } else throw std::invalid_argument("Unknown subresultant output mode");
    if(mode==1) {
        if(s.size()!=left.size() || s.size()!=right.size())
            throw std::runtime_error("Malformed CGAL subresultant cofactor sequence");
        for(std::size_t i=0;i<s.size();++i)
            if(left[i]*p+right[i]*q!=s[i]) throw std::runtime_error("CGAL subresultant cofactor identity does not hold");
    }
    return {sequence(s),sequence(left),sequence(right)};
}

template<class D>
Output sturm(const Terms& raw,int axis,int mode)
{
    using C=typename PT<D>::Coefficient_type;
    const auto p=eliminated<D>(raw,axis);
    using PTD=PT<D>;
    std::vector<D> s,left,right;
    if(mode==0) typename PTD::Sturm_habicht_sequence{}(p,std::back_inserter(s));
    else if(mode==1) typename PTD::Sturm_habicht_sequence_with_cofactors{}(p,std::back_inserter(s),std::back_inserter(left),std::back_inserter(right));
    else if(mode==2) {
        std::vector<C> principal;
        typename PTD::Principal_sturm_habicht_sequence{}(p,std::back_inserter(principal));
        return {sequence(principal),{},{}};
    } else throw std::invalid_argument("Unknown Sturm–Habicht output mode");
    if(mode==1) {
        if(s.size()!=left.size() || s.size()!=right.size())
            throw std::runtime_error("Malformed CGAL Sturm–Habicht cofactor sequence");
        const auto diff=typename PTD::Differentiate{}(p);
        for(std::size_t i=0;i<s.size();++i)
            if(left[i]*p+right[i]*diff!=s[i]) throw std::runtime_error("CGAL Sturm–Habicht cofactor identity does not hold");
    }
    return {sequence(s),sequence(left),sequence(right)};
}
} // namespace

void bind_polynomial_elimination(nb::module_& m)
{
    m.def("subresultants",[](int d,const Terms& a,const Terms& b,int axis,int mode){
        check_axis(axis,d);
        if(d==1) return subresultants<P1>(a,b,axis,mode);
        if(d==2) return subresultants<P2>(a,b,axis,mode);
        throw std::invalid_argument("Elimination is limited to one or two variables");
    });
    m.def("sturm",[](int d,const Terms& a,int axis,int mode){
        check_axis(axis,d);
        if(d==1) return sturm<P1>(a,axis,mode);
        if(d==2) return sturm<P2>(a,axis,mode);
        throw std::invalid_argument("Elimination is limited to one or two variables");
    });
}
