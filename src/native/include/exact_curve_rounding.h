#pragma once
#include <CGAL/number_utils.h>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace exact_curve {
template<class FT,class Exact>
double rounded(const Exact& exact)
{
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(std::uint64_t));
    const bool negative=exact<FT(0);
    const Exact value=negative ? -exact : exact;
    const double cap=(std::numeric_limits<double>::max)();
    if (value>FT(cap))
        throw std::overflow_error("Exact circular result exceeds float64 range");
    double below=0.,above=cap;
    const double approx=CGAL::to_double(value);
    bool bracketed=false;
    if (std::isfinite(approx) && approx>=0.) {
        const FT candidate(approx);
        if (value==candidate) return negative ? -approx : approx;
        if (value<candidate && approx>0.) {
            above=approx;
            below=std::nextafter(approx,0.);
            bracketed=!(value<FT(below));
        } else if (value>candidate && approx<cap) {
            below=approx;
            above=std::nextafter(approx,cap);
            bracketed=!(value>FT(above));
        }
    }
    if (!bracketed) {
        std::uint64_t lo=0,hi=std::bit_cast<std::uint64_t>(cap);
        while (hi-lo>1) {
            const auto mid=lo+(hi-lo)/2;
            const double x=std::bit_cast<double>(mid);
            if (value<FT(x)) hi=mid;
            else lo=mid;
        }
        below=std::bit_cast<double>(lo);
        above=std::bit_cast<double>(hi);
    }
    const FT midpoint=(FT(below)+FT(above))/FT(2);
    const double out=(value>midpoint || (value==midpoint && (std::bit_cast<std::uint64_t>(below)&1)))
        ? above : below;
    return negative ? -out : out;
}

} // namespace exact_curve
