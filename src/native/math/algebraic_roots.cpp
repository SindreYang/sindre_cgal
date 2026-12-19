// CGAL 代数内核的一元实根隔离：精确重数与保守浮点包围区间。
#include "compas.h"
#include <CGAL/Exact_rational.h>
#include <CGAL/BOOST_MP_arithmetic_kernel.h>
#include <CGAL/Algebraic_kernel_d_1.h>
#include <bit>
#include <cstdint>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace {
using Q=CGAL::Exact_rational;
using Kernel=CGAL::Algebraic_kernel_d_1<Q>;
using Root=Kernel::Algebraic_real_1;
using Matrix=compas::RowMatrixXd;
using Ids=Eigen::VectorXi;
constexpr int max_degree=256;
constexpr std::uint64_t sign_bit=std::uint64_t(1)<<63;
static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559
              && std::numeric_limits<double>::digits==53);

std::uint64_t ordered_key(double x)
{
    const auto u=std::bit_cast<std::uint64_t>(x);
    return (u&sign_bit)?~u:u^sign_bit;
}

double from_key(std::uint64_t key)
{
    return std::bit_cast<double>((key&sign_bit)?key^sign_bit:~key);
}

std::pair<double,double> floating_bounds(const Root& root)
{
    // 在有限 IEEE-754 值组成的单调序列上二分。每次用原生代数根与
    // 精确有理端点比较，不依赖 MPFI，也不通过近似根猜测舍入方向。
    const auto max=(std::numeric_limits<double>::max)();
    const auto inf=std::numeric_limits<double>::infinity();
    const auto l=root.compare(Q(-max)), h=root.compare(Q(max));
    if (l==CGAL::SMALLER) return {-inf,-max};
    if (l==CGAL::EQUAL) return {-max,-max};
    if (h==CGAL::LARGER) return {max,inf};
    if (h==CGAL::EQUAL) return {max,max};
    auto low=ordered_key(-max), high=ordered_key(max);
    while (high-low>1) {
        const auto middle=low+(high-low)/2;
        const auto value=from_key(middle);
        const auto side=root.compare(Q(value));
        if (side==CGAL::EQUAL) return {value,value};
        if (side==CGAL::SMALLER) high=middle;
        else low=middle;
    }
    return {from_key(low),from_key(high)};
}

std::tuple<Matrix,Ids> isolate(const Eigen::VectorXd& coefficients)
{
    if (!coefficients.size() || !coefficients.allFinite())
        throw std::invalid_argument("Expected a nonempty finite polynomial coefficient vector");
    auto count=coefficients.size();
    while (count>0 && coefficients(count-1)==0.) --count;
    if (!count) throw std::invalid_argument("The zero polynomial has infinitely many roots");
    if (count==1) return {Matrix(0,2),Ids(0)};
    if (count>max_degree+1) throw std::invalid_argument("Polynomial degree exceeds 256");
    std::vector<Q> c;
    c.reserve(count);
    for (Eigen::Index i=0;i<count;++i) c.emplace_back(coefficients(i));
    const Kernel::Polynomial_1 polynomial(c.begin(),c.end());
    std::vector<std::pair<Root,int>> roots;
    Kernel{}.solve_1_object()(polynomial,std::back_inserter(roots));
    Matrix bounds(roots.size(),2);
    Ids multiplicities(roots.size());
    int total=0;
    for (std::size_t i=0;i<roots.size();++i) {
        const auto& [root,m]=roots[i];
        if (m<1 || m>count-1-total || (i && !(roots[i-1].first<root)))
            throw std::runtime_error("CGAL returned inconsistent distinct roots or multiplicities");
        const auto [a,b]=floating_bounds(root);
        bounds.row(i)<<a,b;
        multiplicities(i)=m;
        total+=m;
    }
    return {std::move(bounds),std::move(multiplicities)};
}
}

NB_MODULE(_algebraic_roots,m)
{
    m.def("isolate",&isolate,"coefficients"_a,nb::call_guard<nb::gil_scoped_release>());
}
