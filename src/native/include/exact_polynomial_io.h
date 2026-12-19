// 以有界十六进制成对字符串传输有理数，避免 float64 截断。
#pragma once
#include <CGAL/Exact_integer.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/BOOST_MP_arithmetic_kernel.h>
#include <CGAL/Fraction_traits.h>
#include <CGAL/Polynomial.h>
#include <CGAL/Polynomial_traits_d.h>
#include <algorithm>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace exact_polynomial {
using Q=CGAL::Exact_rational;
using P=CGAL::Polynomial<Q>;
using F=CGAL::Fraction_traits<Q>;
using Z=F::Numerator_type;
using Ratio=std::pair<std::string,std::string>;
using Coeffs=std::vector<Ratio>;

inline Z integer(const std::string& text)
{
    if(text.empty() || text.size()>1025) throw std::invalid_argument("Exact integer exceeds the native input budget");
    const bool negative=text[0]=='-';
    if(negative && text.size()==1) throw std::invalid_argument("Invalid hexadecimal integer");
    Z out(0);
    for(std::size_t i=negative?1:0;i<text.size();++i) {
        const char c=text[i];
        const int n=c>='0'&&c<='9'?c-'0':(c>='a'&&c<='f'?c-'a'+10:-1);
        if(n<0) throw std::invalid_argument("Invalid hexadecimal exact coefficient");
        out*=16;
        out+=n;
    }
    return negative?Z(-out):out;
}

inline Q number(const Ratio& raw)
{
    const auto num=integer(raw.first),den=integer(raw.second);
    if(den<=0) throw std::invalid_argument("Exact coefficient denominator must be positive");
    return F::Compose{}(num,den);
}

inline Ratio encoded(const Q& value)
{
    F::Numerator_type n;
    F::Denominator_type d;
    F::Decompose{}(value,n,d);
    std::ostringstream a,b;
    if(n<0){a<<'-';n=-n;}
    a<<std::hex<<n;
    b<<std::hex<<d;
    return {a.str(),b.str()};
}

inline Coeffs coefficients(const P& p)
{
    if(CGAL::is_zero(p)) return {encoded(Q(0))};
    Coeffs out;
    for(auto it=p.begin();it!=p.end();++it) out.push_back(encoded(*it));
    return out;
}

inline P poly_1(const Coeffs& raw,int degree=256)
{
    if(raw.empty() || raw.size()>static_cast<std::size_t>(degree+1))
        throw std::invalid_argument("Invalid or oversized exact polynomial coefficients");
    std::vector<Q> c;
    c.reserve(raw.size());
    for(const auto& r:raw) c.push_back(number(r));
    return P(c.begin(),c.end());
}

template<class T>
auto interval(const std::pair<T,T>& k)
{
    return std::make_pair(encoded(Q(k.first)),encoded(Q(k.second)));
}
} // namespace exact_polynomial
