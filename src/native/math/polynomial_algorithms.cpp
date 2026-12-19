// CGAL Polynomial 一元有理系数公因子和平方自由分解，不经实根近似。
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/BOOST_MP_arithmetic_kernel.h>
#include <CGAL/Fraction_traits.h>
#include <CGAL/Polynomial.h>
#include <CGAL/Polynomial_traits_d.h>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace nb=nanobind;
using namespace nb::literals;

namespace {
using Q=CGAL::Exact_rational;
using P=CGAL::Polynomial<Q>;
using PT=CGAL::Polynomial_traits_d<P>;
using Array=nb::ndarray<nb::numpy,nb::shape<-1>,nb::c_contig,nb::device::cpu,nb::ro>;
using Rational=std::pair<std::string,std::string>;
using Coefficients=std::vector<Rational>;
constexpr std::size_t max_degree=256;

template<class T>
P read(const T* ptr,std::size_t size)
{
    if constexpr (std::is_same_v<T,double>) {
        for (std::size_t i=0;i<size;++i)
            if (!std::isfinite(ptr[i])) throw std::invalid_argument("Expected finite polynomial coefficients");
    }
    while (size && ptr[size-1]==T(0)) --size;
    if (size>max_degree+1)
        throw std::invalid_argument("Polynomial degree exceeds 256");
    if (!size) return P(Q(0));
    std::vector<Q> c;
    c.reserve(size);
    for (std::size_t i=0;i<size;++i) c.emplace_back(ptr[i]);
    return P(c.begin(),c.end());
}

P polynomial(const Array& values)
{
    const auto n=values.size();
    if (!n) throw std::invalid_argument("Expected at least one polynomial coefficient");
    // Python 层只做 NumPy 格式归一，不经 double 整数缩窄。
    if (values.dtype()==nb::dtype<double>())
        return read(static_cast<const double*>(values.data()),n);
    if (values.dtype()==nb::dtype<std::int64_t>())
        return read(static_cast<const std::int64_t*>(values.data()),n);
    if (values.dtype()==nb::dtype<std::uint64_t>())
        return read(static_cast<const std::uint64_t*>(values.data()),n);
    throw std::invalid_argument("Expected float64, int64 or uint64 polynomial coefficients");
}

P monic(const P& p)
{
    if (CGAL::is_zero(p)) return p;
    const Q leading=p.lcoeff();
    std::vector<Q> c;
    c.reserve(p.degree()+1);
    for (auto i=p.begin();i!=p.end();++i) c.emplace_back(*i/leading);
    return P(c.begin(),c.end());
}

Rational ratio(const Q& q)
{
    using Fractions=CGAL::Fraction_traits<Q>;
    Fractions::Numerator_type n;
    Fractions::Denominator_type d;
    Fractions::Decompose{}(q,n,d);
    // 以十六进制跨语言保留任意位宽；避开 Python 十进制大整数解析长度限制。
    std::ostringstream ns,ds;
    if (n<0) { ns<<'-'; n=-n; }
    ns<<std::hex<<n;
    ds<<std::hex<<d;
    return {ns.str(),ds.str()};
}

Coefficients coefficients(const P& p)
{
    if (CGAL::is_zero(p)) return {ratio(Q(0))};
    Coefficients out;
    out.reserve(p.degree()+1);
    for (auto i=p.begin();i!=p.end();++i) out.push_back(ratio(*i));
    return out;
}

Coefficients gcd(const Array& left,const Array& right)
{
    const P a=polynomial(left), b=polynomial(right);
    if (CGAL::is_zero(a)) return coefficients(monic(b));
    if (CGAL::is_zero(b)) return coefficients(monic(a));
    return coefficients(monic(PT::Gcd_up_to_constant_factor{}(a,b)));
}

Rational resultant(const Array& left,const Array& right)
{
    const P a=polynomial(left), b=polynomial(right);
    if (CGAL::is_zero(a) || CGAL::is_zero(b)) return ratio(Q(0));
    // 常数边界显式处理，非平凡结式直接委托 CGAL。
    if (a.degree()==0 || b.degree()==0) {
        const P& constant=a.degree()==0 ? a : b;
        const int exponent=a.degree()==0 ? b.degree() : a.degree();
        Q value(1);
        for (int i=0;i<exponent;++i) value*=constant.lcoeff();
        return ratio(value);
    }
    return ratio(PT::Resultant{}(a,b));
}

auto square_free(const Array& values)
{
    const P p=polynomial(values);
    if (CGAL::is_zero(p))
        throw std::invalid_argument("A zero polynomial has no square-free decomposition");
    std::vector<Coefficients> out;
    std::vector<int> multiplicities;
    if (p.degree()==0) return std::make_tuple(ratio(p.lcoeff()),out,multiplicities);
    std::vector<std::pair<P,int>> native;
    PT::Square_free_factorize_up_to_constant_factor{}(p,std::back_inserter(native));
    std::map<int,P> grouped;
    int total=0;
    for (const auto& [f,m]:native) {
        if (CGAL::is_zero(f) || m<1)
            throw std::runtime_error("CGAL returned an invalid polynomial factor");
        if (f.degree()==0) continue;
        if (m>(p.degree()-total)/f.degree())
            throw std::runtime_error("CGAL returned a polynomial factor of inconsistent degree");
        total+=f.degree()*m;
        const auto [it,created]=grouped.emplace(m,monic(f));
        if (!created) it->second*=monic(f);
    }
    if (total!=p.degree())
        throw std::runtime_error("CGAL factor degrees do not sum to the input degree");
    // 核对单位因子已经移到原首项。所有分量以精确首一系数重组。
    P rebuilt(p.lcoeff());
    for (const auto& [m,f]:grouped) {
        for (int i=0;i<m;++i) rebuilt*=f;
        out.push_back(coefficients(f));
        multiplicities.push_back(m);
    }
    if (rebuilt!=p)
        throw std::runtime_error("CGAL square-free factors do not reconstruct the polynomial");
    return std::make_tuple(ratio(p.lcoeff()),std::move(out),std::move(multiplicities));
}
}

NB_MODULE(_polynomial_algorithms,m)
{
    m.def("gcd",&gcd,"left"_a.noconvert(),"right"_a.noconvert(),
          nb::call_guard<nb::gil_scoped_release>());
    m.def("resultant",&resultant,"left"_a.noconvert(),"right"_a.noconvert(),
          nb::call_guard<nb::gil_scoped_release>());
    m.def("square_free",&square_free,"coefficients"_a.noconvert(),
          nb::call_guard<nb::gil_scoped_release>());
}
