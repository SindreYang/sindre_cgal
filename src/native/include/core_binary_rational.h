// 在目标本地 CORE 代数核中保存 Float64 输入的精确二进制有理数。
#pragma once
#include <CGAL/CORE_algebraic_number_traits.h>
#include <cmath>
#include <cstdint>
#include <limits>

namespace core_number {
using Traits=CGAL::CORE_algebraic_number_traits;
using Rational=Traits::Rational;
inline Rational binary_rational(double x)
{
    if (x==0.) return Rational(0);
    // 精确保留 Float64 的尾数和指数，而不是通过十进制字符串重建。
    constexpr int bits=std::numeric_limits<double>::digits;
    int exponent=0;
    const auto mantissa=std::frexp(std::abs(x),&exponent);
    Traits::Integer n(static_cast<std::uint64_t>(std::ldexp(mantissa,bits))),d(1);
    exponent-=bits;
    if (exponent>=0) n<<=exponent;
    else d<<=-exponent;
    if (x<0.) n=-n;
    return Rational(n,d);
}
}
