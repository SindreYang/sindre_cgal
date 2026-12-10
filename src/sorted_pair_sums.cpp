// CGAL 排序矩阵搜索：不物化笛卡尔和矩阵。
#include "compas.h"
#include <CGAL/Exact_rational.h>
#include <CGAL/sorted_matrix_search.h>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using FT=CGAL::Exact_rational;
using X=Eigen::Ref<const Eigen::VectorXd>;

std::vector<FT> checked(X a)
{
    // CGAL 用有符号整型表示矩阵尺寸，并将每轴填充到下一幂次。
    if (a.size() > (1<<24) || !a.allFinite())
        throw std::invalid_argument("Expected up to 2^24 finite scalar values per axis");
    std::vector<FT> q;
    q.reserve(a.size());
    for (Eigen::Index i=0;i<a.size();++i) {
        if (i && a(i)<a(i-1))
            throw std::invalid_argument("Pair-sum axes must be nondecreasing");
        q.emplace_back(a(i));
    }
    return q;
}

// 已知 CGAL 6.2.1 的 Padded_matrix 将长方形访问的行列上界交叉。
// 给算法只读虚拟方阵，各轴各自延拓最后一个值，不引入任何新的和。
struct SquareSums {
    using Value=FT;
    const std::vector<FT>& a;
    const std::vector<FT>& b;
    int n;
    int number_of_rows() const { return n; }
    int number_of_columns() const { return n; }
    FT operator()(int i,int j) const {
        return a[(std::min)(static_cast<std::size_t>(i),a.size()-1)]
              +b[(std::min)(static_cast<std::size_t>(j),b.size()-1)];
    }
};

auto lower_bound_sum(X left,X right,double bound)
{
    if (!std::isfinite(bound))
        throw std::invalid_argument("Pair-sum threshold must be finite");
    auto a=checked(left),b=checked(right);
    const FT threshold(bound);
    constexpr auto missing=std::tuple<double,int,int>(0.,-1,-1);
    if (a.empty()||b.empty()||a.back()+b.back()<threshold) return missing;
    const SquareSums matrix{a,b,static_cast<int>((std::max)(a.size(),b.size()))};
    const FT value=CGAL::sorted_matrix_search(&matrix,&matrix+1,
        CGAL::sorted_matrix_search_traits_adaptor(
            [&](const FT& q){ return q>=threshold; },matrix));
    if (value<threshold)
        throw std::runtime_error("CGAL sorted-matrix lower bound violates threshold");
    const auto out=CGAL::to_double(value);
    if (!std::isfinite(out))
        throw std::overflow_error("Pair sum exceeds float64 range");

    // 恢复字典序最小的原行见证，用单调双指针而不是展开矩阵。
    int j=static_cast<int>(b.size())-1;
    for (int i=0;i<static_cast<int>(a.size());++i) {
        const FT target=value-a[i];
        while (j>=0 && b[j]>=target) --j;
        if (j+1<static_cast<int>(b.size()) && b[j+1]==target)
            return std::make_tuple(out,i,j+1);
    }
    throw std::runtime_error("CGAL sorted-matrix result has no witness indices");
}
}
NB_MODULE(_sorted_pair_sums,m) {
    m.def("lower_bound_sum",&lower_bound_sum,nb::call_guard<nb::gil_scoped_release>());
}
