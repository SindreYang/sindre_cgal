// CGAL 批量轴对齐盒配对；输出原始数组的行号。
#include "compas.h"
#include <CGAL/box_intersection_d.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using Bounds = compas::RowMatrixXd;
using Pairs = compas::RowMatrixXi;
using Rows = Eigen::Ref<const Bounds>;

template<int D> struct Box {
    using NT = double;
    using ID = std::uint64_t;
    std::array<NT,D> low, high;
    ID row;
    static int dimension() { return D; }
    NT min_coord(int axis) const { return low[axis]; }
    NT max_coord(int axis) const { return high[axis]; }
    ID id() const { return row; }
};

template<int D>
Pairs find_pairs(Rows left,Rows right,bool single,bool closed)
{
    // CGAL 将 ±DBL_MAX 作为无界哨兵。极值输入改用严格保序的端点秩，
    // 不做缩放，避免将相邻的可表示端点合并为同一个坐标。
    constexpr double endpoint=(std::numeric_limits<double>::max)();
    std::array<std::vector<double>,D> ranks;
    if ((left.size() && left.cwiseAbs().maxCoeff()==endpoint)
        || (right.size() && right.cwiseAbs().maxCoeff()==endpoint)) {
        for (int d=0;d<D;++d) {
            auto& axis=ranks[d];
            auto append=[&](Rows input) {
                for (Eigen::Index i=0;i<input.rows();++i) {
                    axis.push_back(input(i,d));
                    axis.push_back(input(i,D+d));
                }
            };
            append(left);
            if (!single) append(right);
            std::sort(axis.begin(),axis.end());
            axis.erase(std::unique(axis.begin(),axis.end()),axis.end());
        }
    }
    auto create=[&](Rows bounds,std::uint64_t offset) {
        std::vector<Box<D>> out;
        out.reserve(bounds.rows());
        for (Eigen::Index i=0;i<bounds.rows();++i) {
            Box<D> box;
            box.row=offset+static_cast<std::uint64_t>(i);
            bool empty=false;
            for (int d=0;d<D;++d) {
                const double low=bounds(i,d),high=bounds(i,D+d);
                if (low>high) throw std::invalid_argument("An AABB minimum exceeds its maximum");
                if (!closed && low==high) empty=true;
                const auto& axis=ranks[d];
                auto rank=[&axis](double x) {
                    if (axis.empty()) return x;
                    return static_cast<double>(std::lower_bound(axis.begin(),axis.end(),x)-axis.begin());
                };
                box.low[d]=rank(low);
                box.high[d]=rank(high);
            }
            if (!empty) out.push_back(box);
        }
        return out;
    };
    auto a=create(left,0);
    const auto topology=closed?CGAL::Box_intersection_d::CLOSED:CGAL::Box_intersection_d::HALF_OPEN;
    const auto right_offset=static_cast<std::uint64_t>(left.rows());
    std::vector<std::array<int,2>> hits;
    // CGAL 可能置换盒子的遍历顺序，按两边各自的原行号确定输出。
    auto callback=[&](const Box<D>& x,const Box<D>& y) {
        if (hits.size()>=static_cast<std::size_t>((std::numeric_limits<int>::max)()))
            throw std::overflow_error("Too many AABB pairs");
        auto first=x.id(),second=y.id();
        if (first>second) std::swap(first,second);
        if (!single) second-=right_offset;
        hits.push_back({static_cast<int>(first),static_cast<int>(second)});
    };
    using Traits = CGAL::Box_intersection_d::Box_traits_d<Box<D>>;
    if (single) {
        if (a.size()>1) CGAL::box_self_intersection_d(a.begin(),a.end(),callback,Traits{},10,topology);
    } else {
        auto b=create(right,right_offset);
        if (!a.empty() && !b.empty())
            CGAL::box_intersection_d(a.begin(),a.end(),b.begin(),b.end(),callback,Traits{},10,topology);
    }
    std::sort(hits.begin(),hits.end());
    hits.erase(std::unique(hits.begin(),hits.end()),hits.end());
    Pairs out(hits.size(),2);
    for (std::size_t i=0;i<hits.size();++i) out.row(i)<<hits[i][0],hits[i][1];
    return out;
}

Pairs intersect(Rows a,Rows b,bool single,bool closed)
{
    constexpr auto int_max=(std::numeric_limits<int>::max)();
    if (a.cols()!=b.cols() || a.rows()>int_max || b.rows()>int_max || !a.allFinite() || !b.allFinite())
        throw std::invalid_argument("Expected matching finite bounds in the int32 row range");
    switch (a.cols()) {
    case 2: return find_pairs<1>(a,b,single,closed);
    case 4: return find_pairs<2>(a,b,single,closed);
    case 6: return find_pairs<3>(a,b,single,closed);
    case 8: return find_pairs<4>(a,b,single,closed);
    default: throw std::invalid_argument("Expected 1D to 4D AABBs");
    }
}
}

NB_MODULE(_box_intersection,m)
{
    m.def("intersect",&intersect,"left"_a,"right"_a,"single"_a,"closed"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
