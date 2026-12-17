#pragma once
#include "exact_polynomial_io.h"
#include <CGAL/Exponent_vector.h>
#include <map>
#include <numeric>
#include <type_traits>

namespace poly_modes {
using namespace exact_polynomial;
using P1=P;
using P2=CGAL::Polynomial<P1>;
using P3=CGAL::Polynomial<P2>;
using Terms=std::vector<std::pair<std::vector<int>,Ratio>>;
using Sequence=std::vector<Terms>;
using FieldTerms=std::vector<std::pair<CGAL::Exponent_vector,Q>>;

template<class D> using PT=CGAL::Polynomial_traits_d<D>;
template<class D> constexpr int dims=PT<D>::d;

inline void check_axis(int axis,int dimension)
{
    if(axis<0 || axis>=dimension) throw std::invalid_argument("Polynomial variable index out of range");
}

inline void exponent(const std::vector<int>& e,int d)
{
    if(e.size()!=static_cast<std::size_t>(d) ||
       std::any_of(e.begin(),e.end(),[](int p){return p<0 || p>64;}) ||
       std::accumulate(e.begin(),e.end(),0)>64)
        throw std::invalid_argument("Exact polynomial degree or dimensions exceed the supported range");
}

template<class D>
D read(const Terms& raw)
{
    if(raw.size()>4096) throw std::invalid_argument("Too many polynomial coefficients");
    std::map<std::vector<int>,Q> merged;
    for(const auto& [powers,c]:raw) {
        exponent(powers,dims<D>);
        merged[powers]+=number(c);
    }
    FieldTerms monomials;
    for(const auto& [e,c]:merged) if(c!=Q(0)) monomials.emplace_back(CGAL::Exponent_vector(e),c);
    return typename PT<D>::Construct_polynomial{}(monomials.begin(),monomials.end());
}

template<class D>
Terms write(const D& p)
{
    Terms out;
    if(CGAL::is_zero(p)) return out;
    if constexpr (std::is_same_v<D,Q>) return {{{},encoded(p)}};
    else {
        FieldTerms terms;
        typename PT<D>::Monomial_representation{}(p,std::back_inserter(terms));
        if(terms.size()>10'000) throw std::runtime_error("Exact polynomial result exceeds the export budget");
        for(const auto& [e,c]:terms) if(c!=Q(0))
            out.emplace_back(std::vector<int>(e.begin(),e.end()),encoded(c));
    }
    return out;
}

template<class V>
Sequence sequence(const V& raw)
{
    Sequence out;
    for (const auto& p:raw) out.push_back(write(p));
    return out;
}

template<class F>
decltype(auto) dimension(int d,const F& f)
{
    if(d==1) return f.template operator()<P1>();
    if(d==2) return f.template operator()<P2>();
    if(d==3) return f.template operator()<P3>();
    throw std::invalid_argument("Supported polynomial spaces have one to three variables");
}
} // namespace poly_modes
