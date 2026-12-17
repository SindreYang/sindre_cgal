// 扩展核精确齐次坐标和 CGAL Nef_3 模块之间的桥接。
#pragma once
#include "nef_geometry_contract.h"
#include <CGAL/Exact_integer.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Extended_homogeneous.h>
#include <CGAL/Fraction_traits.h>
#include <CGAL/Nef_polyhedron_3.h>
#include <array>
#include <cmath>

namespace spatial_nef_native {
using Z=CGAL::Exact_integer;
using Q=CGAL::Exact_rational;
using Kernel=CGAL::Extended_homogeneous<Z>;
using Nef=CGAL::Nef_polyhedron_3<Kernel>;
using Matrix=compas::RowMatrixXd;

template<std::size_t N>
auto homogeneous(const std::array<double,N>& coordinates)
{
    std::array<Z,N> numerators, denominators;
    Z common(1);
    CGAL::Fraction_traits<Q>::Decompose decompose;
    for (std::size_t i=0;i<N;++i) {
        if (!std::isfinite(coordinates[i]))
            throw std::invalid_argument("Nef coefficients and points must be finite");
        decompose(Q(coordinates[i]),numerators[i],denominators[i]);
        // float64 精确有理表示的约分分母是二的幂，最大者为公分母。
        if (denominators[i]>common) common=denominators[i];
    }
    for (std::size_t i=0;i<N;++i)
        numerators[i]*=common/denominators[i];
    return std::make_pair(std::move(numerators),std::move(common));
}

using Point=Kernel::Point_3;
using Link=Nef::Nef_polyhedron_S2;
using PointRange=std::vector<Point>;
using nef_geometry::VRef;
using nef_geometry::FRef;

inline Point point(double x,double y,double z)
{
    const auto [q,den]=homogeneous(std::array{x,y,z});
    return {q[0],q[1],q[2],den};
}

inline PointRange input_points(VRef v)
{
    PointRange result;
    result.reserve(v.rows());
    for (Eigen::Index i=0;i<v.rows();++i) result.push_back(point(v(i,0),v(i,1),v(i,2)));
    return result;
}

inline bool bounded_selection(const Nef& n)
{
    if (!n.is_bounded()) return false;
    auto outside=n.volumes_begin();
    if (outside==n.volumes_end() || ++outside==n.volumes_end()) return false;
    return !outside->mark();
}

inline bool valid_nef(const Nef& n)
{
    Nef view(n);
    return view.is_valid();
}

Nef from_mesh(VRef,FRef,bool);
Nef from_polygon(VRef);
Nef from_points(VRef);
Nef from_segment(VRef);
Nef from_polylines(VRef,const Eigen::VectorXi&);
nef_geometry::Nef_mesh to_mesh(const Nef&,bool,bool);
}
