// 利用 CGAL 模剩余与 CRT 求整数晶格单纯形的精确有向归一化体积。
#include "compas.h"
#include <CGAL/Chinese_remainder_traits.h>
#include <CGAL/Exact_integer.h>
#include <CGAL/FPU.h>
#include <CGAL/Residue.h>
#include <array>
#include <cstdint>
#include <sstream>
#include <stdexcept>

namespace {
using Z=CGAL::Exact_integer;
using R=CGAL::Residue;
using M=Eigen::Matrix<std::int64_t,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
using Rows=Eigen::Ref<const M>;

constexpr std::array<int,8> primes{67108859,67108837,67108819,67108777,67108763,67108757,67108753,67108747};
struct Preserve_prime {
    int old=R::get_current_prime();
    ~Preserve_prime() { R::set_current_prime(old); }
};

// d! (2^64-1)^d 为绝对行列式上界。6 或 8 个素数的积大于两倍上界。
template<int D>
int determinant_residue(Rows x,Eigen::Index row,int p)
{
    std::array<std::array<R,D>,D> a{};
    for (int i=0;i<D;++i) for(int j=0;j<D;++j) {
        const auto y=x(row,(i+1)*D+j)%p, z=x(row,j)%p;
        a[i][j]=R(static_cast<int>(y-z));
    }
    if constexpr(D==2)
        return (a[0][0]*a[1][1]-a[0][1]*a[1][0]).get_value();
    else
        return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
              - a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
              + a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])).get_value();
}
nb::list volumes(Rows x,int d)
{
    if ((d!=2 && d!=3) || x.cols()!=d*(d+1))
        throw std::invalid_argument("Expected flattened int64 2D triangles or 3D tetrahedra");
    CGAL::Protect_FPU_rounding<true> round(CGAL_FE_TONEAREST);
    Preserve_prime restore;
    const int n=d==2 ? 6 : 8;
    std::array<Z,8> mods, invs, other;
    mods[0]=Z(primes[0]);
    for (int j=1;j<n;++j) {
        const Z pp(primes[j]);
        if (CGAL::extended_euclidean_algorithm(mods[j-1],pp,invs[j],other[j])!=Z(1))
            throw std::logic_error("Internal modulus table is not coprime");
        mods[j]=mods[j-1]*pp;
    }
    const Z range=(Z(1)<<64)-Z(1);
    const Z max_abs=d==2 ? Z(2)*range*range : Z(6)*range*range*range;
    if (mods[n-1] <= Z(2)*max_abs)
        throw std::logic_error("Internal modulus table does not span the determinant bound");
    typename CGAL::Chinese_remainder_traits<Z>::Chinese_remainder combine;
    nb::list out;
    auto pyint=nb::module_::import_("builtins").attr("int");
    for (Eigen::Index i=0;i<x.rows();++i) {
        Z value(0);
        for (int j=0;j<n;++j) {
            const auto p=primes[j];
            R::set_current_prime(p);
            const Z sub(d==2 ? determinant_residue<2>(x,i,p) : determinant_residue<3>(x,i,p));
            if (j==0) value=sub;
            else {
                Z next;
                combine(mods[j-1],Z(p),mods[j],invs[j],other[j],value,sub,next);
                value=std::move(next);
            }
        }
        if (value>max_abs || value< -max_abs)
            throw std::runtime_error("Reconstructed determinant exceeds the int64 simplex bound");
        std::ostringstream s;
        s<<value;
        out.append(pyint(s.str().c_str()));
    }
    return out;
}
}
NB_MODULE(_lattice_volumes,m) { m.def("volumes",&volumes); }
