// CGAL 圆盘偏移/内缩；保留有误差界的原生直线段及圆弧，不转折线。
#include "planar_region.h"
#include <CGAL/approximated_offset_2.h>
#include <CGAL/Polygon_convex_decomposition_2.h>
#include <nanobind/stl/vector.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K=planar::Kernel;
using CircleTraits=CGAL::Gps_circle_segment_traits_2<K>;
using Polygon=CircleTraits::Polygon_2;
using Loop=std::tuple<Eigen::VectorXi,compas::RowMatrixXd>;
using Component=std::vector<Loop>;
using CurvePoint=CircleTraits::Point_2;
using Exported=std::map<std::pair<double,double>,CurvePoint>;

double finite(double x)
{
    if (!std::isfinite(x))
        throw std::overflow_error("Rounded offset output cannot be represented as finite float64");
    return x;
}

void validate(const planar::Region& region,double radius,double eps)
{
    if (!std::isfinite(radius) || radius<=0. || radius>1e100 || radius<1e-100
        || !std::isfinite(eps) || eps<=0. || eps>radius)
        throw std::invalid_argument("Expected radius in [1e-100, 1e100] and error_bound in (0, radius]");
    // 上游把近似分母、斜边长度乘积分母取整；越界本应缩放而非触发未定义转换。
    const double den=std::max(1.,1./std::sqrt(eps));
    constexpr double cap=double(1u<<29);
    if (!std::isfinite(den) || den>=cap)
        throw std::invalid_argument("Error bound is too small for CGAL circular offset; rescale input units");
    auto ring=[&](const planar::Ring& boundary){
        for (auto e=boundary.edges_begin();e!=boundary.edges_end();++e) {
            if (e->is_horizontal() || e->is_vertical()) continue;
            const double d=std::sqrt(CGAL::to_double(e->squared_length()));
            if (!std::isfinite(d) || d*den>=cap || d<1./cap)
                throw std::invalid_argument("Diagonal edge scale exceeds the CGAL offset integer guard; rescale input units");
        }
    };
    ring(region.outer_boundary());
    for (auto h=region.holes_begin();h!=region.holes_end();++h) ring(*h);
}

Loop export_loop(Polygon polygon,CGAL::Orientation desired,Exported& exact)
{
    if (polygon.size()==0 || polygon.orientation()==CGAL::COLLINEAR)
        throw std::runtime_error("CGAL returned an empty or degenerate curved ring");
    if (polygon.orientation()!=desired) polygon.reverse_orientation();
    auto export_point=[&](const CurvePoint& p){
        const auto key=std::make_pair(finite(CGAL::to_double(p.x())),finite(CGAL::to_double(p.y())));
        const auto [it,created]=exact.emplace(key,p);
        if (!created && !p.equals(it->second))
            throw std::overflow_error("Distinct curved boundary vertices collide at float64 precision");
        return key;
    };
    const auto count=polygon.size();
    Eigen::VectorXi kind(count);
    compas::RowMatrixXd data(count,7);
    std::size_t i=0;
    for (auto c=polygon.curves_begin();c!=polygon.curves_end();++c,++i) {
        const auto source=export_point(c->source()), target=export_point(c->target());
        if (source==target)
            throw std::runtime_error("Rounded offset curve is degenerate in float64 output");
        kind[i]=static_cast<int>(c->orientation());
        data.row(i).head<4>()<<source.first,source.second,target.first,target.second;
        if (c->is_linear()) {
            data.row(i).tail<3>().setConstant(std::numeric_limits<double>::quiet_NaN());
        } else {
            const auto support=c->supporting_circle();
            const double r=finite(std::sqrt(CGAL::to_double(support.squared_radius())));
            if (r<=0.) throw std::overflow_error("Rounded offset arc radius is not representable");
            data.row(i).tail<3>()<<finite(CGAL::to_double(support.center().x())),
                                  finite(CGAL::to_double(support.center().y())),r;
        }
    }
    for (std::size_t i=0;i<count;++i)
        if (data.row(i).segment<2>(2)!=data.row((i+1)%count).head<2>())
            throw std::runtime_error("CGAL output boundary is not an ordered closed ring");
    return std::make_tuple(std::move(kind),std::move(data));
}

std::vector<Component> rounded_offset(const planar::RegionRows& rings,double radius,double eps,bool inset,bool decompose)
{
    const auto region=planar::read_region(rings);
    if (inset && region.number_of_holes()!=0)
        throw std::invalid_argument("CGAL approximated inset requires a simple polygon without holes");
    if (decompose && (inset || region.number_of_holes()!=0))
        throw std::invalid_argument("CGAL approximate decomposition offset requires one simple exterior ring");
    validate(region,radius,eps);
    std::vector<Component> result;
    Exported exact;
    if (inset) {
        std::vector<Polygon> output;
        CGAL::approximated_inset_2(region.outer_boundary(),K::FT(radius),eps,std::back_inserter(output));
        result.reserve(output.size());
        for (const auto& c:output) {
            Component component;
            component.push_back(export_loop(c,CGAL::COUNTERCLOCKWISE,exact));
            result.push_back(std::move(component));
        }
    } else {
        const auto output=decompose?CGAL::approximated_offset_2(region.outer_boundary(),K::FT(radius),eps,
                CGAL::Hertel_Mehlhorn_convex_decomposition_2<K>{}):
            CGAL::approximated_offset_2(region,K::FT(radius),eps);
        Component component;
        component.push_back(export_loop(output.outer_boundary(),CGAL::COUNTERCLOCKWISE,exact));
        for (auto h=output.holes_begin();h!=output.holes_end();++h)
            component.push_back(export_loop(*h,CGAL::CLOCKWISE,exact));
        result.push_back(std::move(component));
    }
    return result;
}
}

NB_MODULE(_rounded_offsets_2,m)
{
    m.def("offset",&rounded_offset,"rings"_a,"radius"_a,"error_bound"_a,"inset"_a,"decompose"_a=false);
}
