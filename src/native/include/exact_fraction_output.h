#pragma once

#include <CGAL/MP_Float.h>
#include <boost/multiprecision/cpp_int.hpp>
#include <climits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace sindre::exact_output {
using Integer = boost::multiprecision::cpp_int;
using Rational = boost::multiprecision::cpp_rational;
using Fraction = std::pair<std::string, std::string>;

inline std::string integer_hex(Integer value)
{
    std::ostringstream out;
    if (value < 0) {
        out << '-';
        value = -value;
    }
    out << std::hex << value;
    return out.str();
}

inline Fraction encode(const Rational& value)
{
    return {integer_hex(boost::multiprecision::numerator(value)),
            integer_hex(boost::multiprecision::denominator(value))};
}

inline Fraction encode_quotient(const Rational& numerator, const Rational& denominator)
{
    if (denominator == 0) throw std::runtime_error("Invalid zero denominator from CGAL");
    return encode(Rational(numerator / denominator));
}

inline Rational to_rational(const CGAL::MP_Float& value)
{
    if (value.is_zero()) return Rational(0);
    constexpr auto limb_bits = CHAR_BIT * sizeof(CGAL::MP_Float::limb);
    constexpr int limb_limit = 65536;
    // 不能使用 MP_Float::to_rational：6.2.1 对每个 limb 调用 ldexp，
    // dyadic 超出 double 指数或次正规范围时会溢出或舍入。
    if (!(value.min_exp() >= -limb_limit && value.max_exp() <= limb_limit))
        throw std::overflow_error("Exact CGAL dyadic exponent exceeds the output budget");
    const int low = static_cast<int>(value.min_exp());
    const int high = static_cast<int>(value.max_exp());
    Integer mantissa = 0;
    const Integer base = Integer(1) << limb_bits;
    for (int k = high; k > low; ) {
        mantissa *= base;
        mantissa += value.of_exp(--k);
    }
    const Integer scale = Integer(1) << (static_cast<unsigned>(low < 0 ? -low : low) * limb_bits);
    if (low < 0) return Rational(Rational(mantissa) / scale);
    return Rational(mantissa * scale);
}
}
