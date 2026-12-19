// 通用原生包络图的完整输出：相邻事件、无界空胞和并列来源。
#pragma once
#include "planar_polygons.h"
#include <array>
#include <limits>
#include <set>
#include <tuple>
#include <vector>

namespace envelope_modes_2 {
using Matrix=compas::RowMatrixXd;
constexpr int limit=(std::numeric_limits<int>::max)();

inline int index(std::size_t n)
{
    if (n>limit) throw std::overflow_error("Envelope diagram exceeds int32 indices");
    return static_cast<int>(n);
}

struct Support {
    int kind;
    std::array<double,4> parameters;
};

inline Support line(const planar::Kernel::Line_2& line)
{
    const auto p=line.point(0);
    const auto v=line.to_vector();
    const auto scale=(std::max)(CGAL::abs(v.x()),CGAL::abs(v.y()));
    const auto x=CGAL::to_double(p.x()),y=CGAL::to_double(p.y());
    if (!std::isfinite(x) || !std::isfinite(y))
        throw std::overflow_error("Envelope line anchor exceeds float64 range");
    return {1,{{x,y,CGAL::to_double(v.x()/scale),CGAL::to_double(v.y()/scale)}}};
}

struct CSR {
    std::vector<int> ids;
    std::vector<int> offsets{0};
    template<class Feature> void append(const Feature* feature)
    {
        std::set<int> sources;
        for (auto c=feature->curves_begin();c!=feature->curves_end();++c) sources.insert(c->data());
        if (sources.size()>static_cast<std::size_t>(limit)-ids.size())
            throw std::overflow_error("Envelope source offsets exceed int32");
        ids.insert(ids.end(),sources.begin(),sources.end());
        offsets.push_back(static_cast<int>(ids.size()));
    }

    static Eigen::VectorXi array(const std::vector<int>& values)
    {
        Eigen::VectorXi result(index(values.size()));
        std::copy(values.begin(),values.end(),result.data());
        return result;
    }
};

template<class Diagram,class ExportPoint,class ExportSupport>
auto snapshot(const Diagram& chart,ExportPoint point,ExportSupport support)
{
    std::vector<std::array<double,2>> bounds,events;
    std::vector<Support> supports;
    CSR interval_sources,event_sources;
    const double inf=std::numeric_limits<double>::infinity();
    const double nan=std::numeric_limits<double>::quiet_NaN();
    double start=-inf;
    for (auto e=chart.leftmost();;) {
        const auto v=e->right();
        double stop=inf;
        if (v) {
            const auto value=point(v->point());
            stop=value[0];
            if (!(start<stop)) throw std::overflow_error("Distinct envelope x events coincide in float64");
            events.push_back(value);
            event_sources.append(v);
        }
        bounds.push_back({start,stop});
        supports.push_back(e->is_empty() ? Support{0,{{nan,nan,nan,nan}}} : support(*e->curves_begin()));
        interval_sources.append(e);
        if (!v) break;
        start=stop;
        e=v->right();
    }
    Matrix intervals(index(bounds.size()),2),curves(index(supports.size()),4),ev(index(events.size()),2);
    Eigen::VectorXi kinds(index(supports.size()));
    for (std::size_t i=0;i<bounds.size();++i) {
        intervals.row(i)<<bounds[i][0],bounds[i][1];
        kinds[i]=supports[i].kind;
        for (int j=0;j<4;++j) curves(i,j)=supports[i].parameters[j];
    }
    for (std::size_t i=0;i<events.size();++i) ev.row(i)<<events[i][0],events[i][1];
    return std::make_tuple(std::move(intervals),std::move(kinds),std::move(curves),std::move(ev),
        CSR::array(interval_sources.offsets),CSR::array(interval_sources.ids),
        CSR::array(event_sources.offsets),CSR::array(event_sources.ids));
}
}
