// 原生表面扫掠：线段/圆弧求交、事件和交集保持曲线的分片。
#include "circular_curves_2.h"
#include <CGAL/Surface_sweep_2_algorithms.h>
#include <iterator>
#include <set>
#include <tuple>

namespace {
using namespace circular_curves;

bool intersects(Rows segments,Rows arcs,bool shared_endpoints)
{
    const auto curves=read(segments,arcs);
    if (curves.size()<2) return false;
    Basic traits;
    if (shared_endpoints) {
        const auto compare=traits.compare_xy_2_object();
        const auto less=[&](const Point& a,const Point& b){return compare(a,b)==CGAL::SMALLER;};
        std::set<Point,decltype(less)> ends(less);
        // 只把原输入的端点相接视为额外阳性，不把一条弧的拆分接点算进去。
        for (const auto& curve:curves)
            if (!ends.insert(curve.source()).second || !ends.insert(curve.target()).second)
                return true;
    }
    return CGAL::Surface_sweep_2::do_intersect(curves.begin(),curves.end(),false,traits);
}

compas::RowMatrixXd events(Rows segments,Rows arcs,bool endpoints)
{
    const auto curves=read(segments,arcs);
    std::vector<Point> output;
    Basic traits;
    if (!curves.empty()) CGAL::compute_intersection_points(curves.begin(),curves.end(),
        std::back_inserter(output),endpoints,traits);
    compas::RowMatrixXd result(output.size(),2);
    RoundedPoints rounded;
    for (std::size_t i=0;i<output.size();++i) {
        const auto p=rounded(output[i]);
        result.row(i)<<p.first,p.second;
    }
    return result;
}

auto split(Rows segments,Rows arcs,bool multiple)
{
    const auto curves=read(segments,arcs);
    std::vector<Basic::X_monotone_curve_2> result;
    Basic traits;
    if (!curves.empty()) CGAL::compute_subcurves(curves.begin(),curves.end(),
        std::back_inserter(result),multiple,traits);
    Eigen::VectorXi kinds(result.size());
    compas::RowMatrixXd geometry(result.size(),7);
    RoundedPoints rounded;
    for (std::size_t i=0;i<result.size();++i) {
        const auto& c=result[i];
        const auto a=rounded(c.source()),b=rounded(c.target());
        geometry.row(i).head<4>()<<a.first,a.second,b.first,b.second;
        kinds[i]=static_cast<int>(c.orientation());
        if (c.is_linear()) geometry.row(i).tail<3>().setConstant(std::numeric_limits<double>::quiet_NaN());
        else {
            const auto circle=c.supporting_circle();
            const double radius=round_exact(CGAL::make_sqrt(circle.squared_radius()));
            if (radius<=0) throw std::overflow_error("Swept circular radius collapses in float64");
            geometry.row(i).tail<3>()<<round_exact(circle.center().x()),round_exact(circle.center().y()),radius;
        }
    }
    return std::make_tuple(std::move(kinds),std::move(geometry));
}
}

NB_MODULE(_curved_sweep_2,m)
{
    m.def("intersects",&intersects,"segments"_a,"arcs"_a,"shared_endpoints"_a,nb::call_guard<nb::gil_scoped_release>());
    m.def("events",&events,"segments"_a,"arcs"_a,"endpoints"_a,nb::call_guard<nb::gil_scoped_release>());
    m.def("split",&split,"segments"_a,"arcs"_a,"multiple"_a,nb::call_guard<nb::gil_scoped_release>());
}
