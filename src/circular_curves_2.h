// 精确圆弧与线段的共同输入及代数坐标输出，不对弧做折线近似。
#pragma once
#include "planar_segments.h"
#include <CGAL/Arr_circle_segment_traits_2.h>
#include <CGAL/Root_of_traits.h>
#include <bit>
#include <cstdint>
#include <limits>
#include <tuple>
#include <vector>

namespace circular_curves {
using K=planar::Kernel;
using FT=K::FT;
using Basic=CGAL::Arr_circle_segment_traits_2<K>;
using Point=Basic::Point_2;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;

inline std::vector<Basic::Curve_2> read(Rows segments,Rows arcs)
{
    const auto cap=(std::numeric_limits<int>::max)();
    if (segments.rows()>cap || arcs.rows()>cap-segments.rows() ||
        arcs.cols()!=6 || !arcs.allFinite())
        throw std::invalid_argument("Expected finite circular arc triples and int32 source indices");
    const auto lines=planar::read_segments(segments);
    std::vector<Basic::Curve_2> curves;
    curves.reserve(lines.size()+arcs.rows());
    for (const auto& line:lines) curves.emplace_back(line);
    for (Eigen::Index i=0;i<arcs.rows();++i) {
        const K::Point_2 a(arcs(i,0),arcs(i,1)),m(arcs(i,2),arcs(i,3)),b(arcs(i,4),arcs(i,5));
        if (CGAL::orientation(a,m,b)==CGAL::COLLINEAR)
            throw std::invalid_argument("A circular arc needs three distinct noncollinear points");
        curves.emplace_back(a,m,b);
    }
    return curves;
}

template<class Exact>
double round_exact(const Exact& x)
{
    // 圆根近似可能中间上溢或消去；校对精确相邻值，不可靠时有界二进制搜索。
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(std::uint64_t));
    const bool negative=x<FT(0);
    const Exact u=negative ? -x : x;
    const double cap=(std::numeric_limits<double>::max)();
    if (u>FT(cap)) throw std::overflow_error("Exact circular coordinate exceeds float64");
    double lo=0.,hi=cap;
    const double near=CGAL::to_double(u);
    bool bracket=false;
    if (std::isfinite(near) && near>=0.) {
        if (u==FT(near)) return negative ? -near : near;
        if (u<FT(near) && near>0.) {
            hi=near;
            lo=std::nextafter(near,0.);
            bracket=!(u<FT(lo));
        } else if (u>FT(near) && near<cap) {
            lo=near;
            hi=std::nextafter(near,cap);
            bracket=!(u>FT(hi));
        }
    }
    if (!bracket) {
        std::uint64_t l=0,r=std::bit_cast<std::uint64_t>(cap);
        while (r-l>1) {
            const auto mid=l+(r-l)/2;
            if (u<FT(std::bit_cast<double>(mid))) r=mid; else l=mid;
        }
        lo=std::bit_cast<double>(l); hi=std::bit_cast<double>(r);
    }
    const FT midpoint=(FT(lo)+FT(hi))/FT(2);
    const double chosen=(u>midpoint || (u==midpoint && (std::bit_cast<std::uint64_t>(lo)&1)))?hi:lo;
    return negative ? -chosen : chosen;
}

class RoundedPoints {
    std::map<std::pair<double,double>,Point> points_;
public:
    std::pair<double,double> operator()(const Point& p)
    {
        const auto value=std::make_pair(round_exact(p.x()),round_exact(p.y()));
        const auto [it,inserted]=points_.emplace(value,p);
        if (!inserted && !p.equals(it->second))
            throw std::overflow_error("Distinct circular vertices coincide at float64 precision");
        return value;
    }
};
}
