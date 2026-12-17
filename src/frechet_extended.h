#pragma once
#include "compas.h"
#include <CGAL/Epeck_d.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Frechet_distance.h>
#include <CGAL/squared_distance_2.h>
#include <CGAL/squared_distance_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace frechet_extended {
using Matrix=compas::RowMatrixXd;
using K23=CGAL::Exact_predicates_exact_constructions_kernel;

inline void check(const Matrix& p,int dimension)
{
    if (p.cols()!=dimension || !p.rows() || p.rows()>1000000 || !p.allFinite()
        || p.cwiseAbs().maxCoeff()>1e140)
        throw std::invalid_argument("Expected a nonempty finite polyline at a safe coordinate scale");
}

template<int D>
struct Curve_type {
    using K=std::conditional_t<D<=3,K23,CGAL::Epeck_d<CGAL::Dimension_tag<D>>>;
    using T=std::conditional_t<D==2,CGAL::Frechet_distance_traits_2<K>,
            std::conditional_t<D==3,CGAL::Frechet_distance_traits_3<K>,CGAL::Frechet_distance_traits_d<K>>>;
    using Point=typename T::Point_d;
    using FT=typename K::FT;
    using Curve=std::vector<Point>;

    static Curve convert(const Matrix& p)
    {
        check(p,D);
        Curve out;
        out.reserve(p.rows());
        for (Eigen::Index i=0;i<p.rows();++i) {
            const auto point=[&]() {
                if constexpr (D==2) return Point(p(i,0),p(i,1));
                else if constexpr (D==3) return Point(p(i,0),p(i,1),p(i,2));
                else {
                    std::array<double,D> coords;
                    for (int k=0;k<D;++k) coords[k]=p(i,k);
                    return K().construct_point_d_object()(coords.begin(),coords.end());
                }
            }();
            if (out.empty() || out.back()!=point) out.push_back(point);
        }
        return out;
    }

    static FT squared(const Point& p,const Point& q)
    {
        if constexpr (D<=3) return CGAL::squared_distance(p,q);
        else return K().squared_distance_d_object()(p,q);
    }

    static bool too_far(const Curve& a,const Curve& b,double threshold)
    {
        const FT square=CGAL::square(FT(threshold));
        const auto far=[&](const Point& p,const Point& q){return squared(p,q)>square;};
        if (far(a.front(),b.front()) || far(a.back(),b.back())) return true;
        if (a.size()==1)
            return std::any_of(b.begin(),b.end(),[&](const Point& q){return far(a.front(),q);});
        if (b.size()==1)
            return std::any_of(a.begin(),a.end(),[&](const Point& q){return far(b.front(),q);});
        return CGAL::is_Frechet_distance_larger(a,b,threshold,CGAL::parameters::geom_traits(T{}));
    }

    static std::pair<double,double> interval(const Curve& a,const Curve& b,double error,double span)
    {
        std::pair<double,double> range;
        if (a.size()==1 || b.size()==1) {
            const auto& site=a.size()==1?a.front():b.front();
            const auto& poly=a.size()==1?b:a;
            FT largest(0);
            for (const auto& p:poly) largest=(std::max)(largest,squared(site,p));
            const auto [low,high]=CGAL::to_interval(largest);
            range={std::sqrt((std::max)(0.,low)),std::sqrt((std::max)(0.,high))};
        } else {
            range=CGAL::bounded_error_Frechet_distance(a,b,error*.5,CGAL::parameters::geom_traits(T{}));
        }
        const double rounding=8*std::numeric_limits<double>::epsilon()*span;
        range.first=(std::max)(0.,range.first-rounding);
        range.second+=rounding;
        if (!std::isfinite(range.first) || !std::isfinite(range.second)
            || range.second<range.first || range.second-range.first>error)
            throw std::runtime_error("CGAL did not return a usable enclosing Frechet interval");
        return range;
    }
};
} // namespace frechet_extended
