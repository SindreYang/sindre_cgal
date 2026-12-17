// CGAL 线性 traits 真无界原语，不将直线和射线离散或裁成有限线段。
#include "envelope_modes_2.h"
#include <CGAL/Arr_curve_data_traits_2.h>
#include <CGAL/Arr_linear_traits_2.h>
#include <CGAL/Envelope_diagram_1.h>
#include <CGAL/envelope_2.h>

namespace {
using namespace envelope_modes_2;
using K=planar::Kernel;
using Basic=CGAL::Arr_linear_traits_2<K>;
using Traits=CGAL::Arr_curve_data_traits_2<Basic,int>;
using Diagram=CGAL::Envelope_diagram_1<Traits>;
using Rows=Eigen::Ref<const Matrix>;

auto envelope(Rows data,bool lower)
{
    if (data.cols()!=5 || data.rows()>limit || !data.allFinite())
        throw std::invalid_argument("Expected finite Nx5 line/segment/ray rows within int32 limits");
    std::vector<Traits::X_monotone_curve_2> input;
    input.reserve(data.rows());
    for (Eigen::Index i=0;i<data.rows();++i) {
        const auto kind=data(i,0);
        const K::Point_2 a(data(i,1),data(i,2)),b(data(i,3),data(i,4));
        if (a==b) throw std::invalid_argument("A linear primitive needs two distinct points");
        if (kind!=0 && a.x()==b.x())
            throw std::invalid_argument("An unbounded envelope ray or line must not be vertical");
        if (kind==0) input.emplace_back(Basic::X_monotone_curve_2(K::Segment_2(a,b)),static_cast<int>(i));
        else if (kind==1) input.emplace_back(Basic::X_monotone_curve_2(K::Ray_2(a,b)),static_cast<int>(i));
        else if (kind==2) input.emplace_back(Basic::X_monotone_curve_2(K::Line_2(a,b)),static_cast<int>(i));
        else throw std::invalid_argument("Primitive kind must be 0 (segment), 1 (ray) or 2 (line)");
    }
    Diagram chart;
    if (!input.empty()) {
        if (lower) CGAL::lower_envelope_x_monotone_2(input.begin(),input.end(),chart);
        else CGAL::upper_envelope_x_monotone_2(input.begin(),input.end(),chart);
    }
    return snapshot(chart,[](const K::Point_2& p) {
        const auto x=CGAL::to_double(p.x()),y=CGAL::to_double(p.y());
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::overflow_error("Envelope event exceeds float64 range");
        return std::array<double,2>{{x,y}};
    },[](const Traits::X_monotone_curve_2& curve) {
        return line(curve.supporting_line());
    });
}
}

NB_MODULE(_linear_envelope_2,m)
{
    m.def("envelope",&envelope,"primitives"_a,"lower"_a,nb::call_guard<nb::gil_scoped_release>());
}
