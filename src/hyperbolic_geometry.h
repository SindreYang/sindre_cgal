// 解析 Poincaré 测地弧的共有输出合同。辨别直径、圆弧、重合对偶点。
#pragma once
#include "compas.h"
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <variant>

namespace hyperbolic_geometry {
using Segment=std::tuple<int,compas::RowMatrixXd,Eigen::RowVector2d,double>;

template<class Point>
Eigen::RowVector2d preview(const Point& p)
{
    const double x=CGAL::to_double(p.x()),y=CGAL::to_double(p.y());
    if(!std::isfinite(x)||!std::isfinite(y)) throw std::runtime_error("A hyperbolic coordinate is not representable");
    return {x,y};
}

template<class Point>
Segment singleton(const Point& p)
{
    compas::RowMatrixXd rows(2,2);
    rows.row(0)=rows.row(1)=preview(p);
    return {2,std::move(rows),Eigen::RowVector2d::Zero(),0.};
}

template<class Variant>
Segment export_segment(const Variant& native)
{
    return std::visit([](const auto& s) -> Segment {
        compas::RowMatrixXd rows(2,2);
        rows.row(0)=preview(s.source());rows.row(1)=preview(s.target());
        if constexpr (requires { s.supporting_circle(); }) {
            const auto c=s.supporting_circle();
            const double r=CGAL::to_double(c.squared_radius());
            if(!std::isfinite(r)||!(r>0.)) throw std::runtime_error("A hyperbolic support circle is not representable");
            return {1,std::move(rows),preview(c.center()),r};
        } else return {0,std::move(rows),Eigen::RowVector2d::Zero(),0.};
    },native);
}
}
