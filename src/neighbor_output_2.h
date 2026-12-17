// 从原生邻域坐标导出分组，并在拟合之前保护零距离或秩不足输入。
#pragma once
#include "planar_segments.h"
#include <CGAL/Interpolation_gradient_fitting_traits_2.h>
#include <CGAL/sibson_gradient_fitting.h>
#include <algorithm>
#include <limits>
#include <optional>
#include <tuple>

namespace neighbor_modes {
using K=planar::Kernel;
using FT=K::FT;
using Point=K::Point_2;
using Matrix=compas::RowMatrixXd;
using Values=Eigen::Ref<const Eigen::VectorXd>;
using Pair=std::pair<Point,FT>;

inline double finite(const FT& value)
{
    const double out=CGAL::to_double(CGAL::exact(value));
    if (!std::isfinite(out)) throw std::overflow_error("Native interpolation result exceeds float64 range");
    return out;
}

struct CSR {
    Eigen::VectorXi offsets;
    std::vector<int> ids;
    std::vector<double> values;
    explicit CSR(Eigen::Index n) : offsets(Eigen::VectorXi::Zero(n+1)) {}

    void append(Eigen::Index row,std::vector<std::pair<int,FT>>& entries,const FT& norm)
    {
        if (!entries.empty()) {
            if (norm<=0) throw std::runtime_error("Native neighbors have invalid normalization");
            std::sort(entries.begin(),entries.end(),[](const auto& a,const auto& b){ return a.first<b.first; });
            constexpr auto cap=static_cast<std::size_t>((std::numeric_limits<int>::max)());
            if (entries.size()>cap-ids.size()) throw std::overflow_error("Neighbor references exceed int32");
            for (const auto& [id,w]:entries) {
                const auto value=finite(w/norm);
                if (value<0 || value>1) throw std::runtime_error("Invalid normalized native neighbor weight");
                ids.push_back(id);
                values.push_back(value);
            }
        }
        offsets[row+1]=static_cast<int>(ids.size());
    }

    auto finish()
    {
        Eigen::VectorXi ii(ids.size());
        Eigen::VectorXd vv(values.size());
        std::copy(ids.begin(),ids.end(),ii.data());
        std::copy(values.begin(),values.end(),vv.data());
        return std::make_tuple(std::move(offsets),std::move(ii),std::move(vv));
    }
};

template<class ValuesAt>
std::optional<K::Vector_2> gradient(const std::vector<Pair>& raw,const FT& norm,
                                   const Point& p,const FT& at,ValuesAt values)
{
    if (!(norm>0) || raw.size()<2) return std::nullopt;
    std::optional<Point> first;
    bool rank_two=false;
    for (const auto& [q,w]:raw) {
        if (!(w>0) || q==p) return std::nullopt;
        if (!first) first=q;
        else if (!CGAL::collinear(p,*first,q)) rank_two=true;
    }
    if (!rank_two) return std::nullopt;
    return CGAL::sibson_gradient_fitting(raw.begin(),raw.end(),norm,p,at,values,
                                       CGAL::Interpolation_gradient_fitting_traits_2<K>());
}
}
