// 原生 Clipped-circle 包络，包括一般输入的单调分解与显式单调输入。
#include "circular_curves_2.h"
#include "envelope_modes_2.h"
#include <CGAL/Arr_curve_data_traits_2.h>
#include <CGAL/Envelope_diagram_1.h>
#include <CGAL/envelope_2.h>
#include <iterator>
#include <variant>

namespace {
using namespace circular_curves;
using namespace envelope_modes_2;
using Traits=CGAL::Arr_curve_data_traits_2<Basic,int>;
using Diagram=CGAL::Envelope_diagram_1<Traits>;

auto envelope(Rows segments,Rows arcs,bool lower,bool x_monotone)
{
    const auto curves=read(segments,arcs);
    Diagram chart;
    if (x_monotone) {
        Basic traits;
        const auto decompose=traits.make_x_monotone_2_object();
        std::vector<Traits::X_monotone_curve_2> input;
        input.reserve(curves.size());
        for (std::size_t i=0;i<curves.size();++i) {
            std::vector<std::variant<Point,Basic::X_monotone_curve_2>> parts;
            decompose(curves[i],std::back_inserter(parts));
            if (parts.size()!=1 || !std::holds_alternative<Basic::X_monotone_curve_2>(parts.front()))
                throw std::invalid_argument("An input curve is not x-monotone");
            input.emplace_back(std::get<Basic::X_monotone_curve_2>(parts.front()),static_cast<int>(i));
        }
        if (!input.empty()) {
            if (lower) CGAL::lower_envelope_x_monotone_2(input.begin(),input.end(),chart);
            else CGAL::upper_envelope_x_monotone_2(input.begin(),input.end(),chart);
        }
    } else {
        std::vector<Traits::Curve_2> input;
        input.reserve(curves.size());
        for (std::size_t i=0;i<curves.size();++i) input.emplace_back(curves[i],static_cast<int>(i));
        if (!input.empty()) {
            if (lower) CGAL::lower_envelope_2(input.begin(),input.end(),chart);
            else CGAL::upper_envelope_2(input.begin(),input.end(),chart);
        }
    }
    return snapshot(chart,[](const Point& p) {
        return std::array<double,2>{{round_exact(p.x()),round_exact(p.y())}};
    },[](const Traits::X_monotone_curve_2& curve) -> Support {
        if (curve.is_linear()) return line(curve.supporting_line());
        const auto c=curve.supporting_circle();
        const bool upper=(curve.orientation()==CGAL::CLOCKWISE)==curve.is_directed_right();
        const double r=round_exact(CGAL::make_sqrt(c.squared_radius()));
        if (r<=0) throw std::overflow_error("Envelope arc radius collapses in float64");
        return {upper ? 3 : 2,{{round_exact(c.center().x()),round_exact(c.center().y()),r,
            std::numeric_limits<double>::quiet_NaN()}}};
    });
}
}

NB_MODULE(_curved_envelope_2,m)
{
    m.def("envelope",&envelope,"segments"_a,"arcs"_a,"lower"_a,"x_monotone"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
