#pragma once
#include "compas.h"
#include <CGAL/Random.h>
#include <cmath>

namespace cgal_generator {
using D=compas::RowMatrixXd;
using A=Eigen::Ref<const D>;
using I=Eigen::Ref<const compas::RowMatrixXi>;
using K=compas::Kernel;

inline void check_count(int n,int d)
{
    if(n<0 || n>2'000'000 || d<1 || d>32 || static_cast<long long>(n)*d>9'000'000)
        throw std::invalid_argument("Point count or dimension exceeds the sampling limit");
}
inline void check_coordinates(A x,int d)
{
    if (x.cols()!=d || x.rows()==0 || x.rows()>1'000'000 || !x.allFinite() || (x.cwiseAbs().array()>1e50).any())
        throw std::invalid_argument("Expected finite representable point coordinates");
}
inline void check_radius(double r)
{
    if (!std::isfinite(r) || r<1e-100 || r>1e50)
        throw std::invalid_argument("Radius or half-extent must be positive and representable");
}
inline double coordinate(const K::Point_2& p,int j) { return j==0 ? p.x() : p.y(); }
inline double coordinate(const K::Point_3& p,int j) { return j==0 ? p.x() : (j==1 ? p.y() : p.z()); }
template<class P> double coordinate(const P& p,int j) { return p.cartesian(j); }

template<class G>
D sample(G g,int n,int d)
{
    D rows(n,d);
    for(int i=0;i<n;++i) {
        for(int j=0;j<d;++j) rows(i,j)=coordinate(*g,j);
        if(i+1<n) ++g;
    }
    if(!rows.allFinite()) throw std::runtime_error("CGAL produced a non-finite sample");
    return rows;
}
template<class P>
D matrix(const std::vector<P>& p,int d)
{
    D out(p.size(),d);
    for(std::size_t i=0;i<p.size();++i)
        for(int j=0;j<d;++j) out(i,j)=coordinate(p[i],j);
    if(!out.allFinite()) throw std::runtime_error("CGAL produced a non-finite point");
    return out;
}
} // namespace cgal_generator
