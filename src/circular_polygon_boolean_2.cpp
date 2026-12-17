// CGAL 圆弧 traits 正则布尔，保留原生解析圆弧，而不是离散化输入。
#include "circular_curves_2.h"
#include <CGAL/Boolean_set_operations_2/Gps_polygon_validation.h>
#include <CGAL/General_polygon_set_2.h>
#include <CGAL/Gps_circle_segment_traits_2.h>
#include <iterator>
#include <variant>

namespace {
using namespace circular_curves;
using Traits=CGAL::Gps_circle_segment_traits_2<K>;
using Poly=Traits::Polygon_2;
using Region=Traits::Polygon_with_holes_2;
using Set=CGAL::General_polygon_set_2<Traits>;
using Curve=Traits::X_monotone_curve_2;
using Matrix=compas::RowMatrixXd;

Poly read_boundary(const Matrix& rows,CGAL::Orientation desired,const Traits& traits)
{
    if (rows.rows()<2 || rows.cols()!=6)
        throw std::invalid_argument("Expected a circular ring of (sx,sy,mx,my,tx,ty) rows");
    std::vector<Curve> output;
    for (Eigen::Index i=0;i<rows.rows();++i) {
        if (!rows.row(i).head<2>().allFinite() || !rows.row(i).tail<2>().allFinite())
            throw std::invalid_argument("Circular ring endpoints must be finite");
        const K::Point_2 a(rows(i,0),rows(i,1)), b(rows(i,4),rows(i,5));
        if (a==b) throw std::invalid_argument("A circular ring edge requires distinct endpoints");
        Basic::Curve_2 c;
        if (std::isnan(rows(i,2)) && std::isnan(rows(i,3)))
            c=Basic::Curve_2(K::Segment_2(a,b));
        else {
            if (!std::isfinite(rows(i,2)) || !std::isfinite(rows(i,3)))
                throw std::invalid_argument("Use a finite arc middle point or two NaNs for a segment");
            const K::Point_2 mid(rows(i,2),rows(i,3));
            if (CGAL::collinear(a,mid,b)) throw std::invalid_argument("A circular arc requires three noncollinear points");
            c=Basic::Curve_2(a,mid,b);
        }
        std::vector<std::variant<Point,Curve>> pieces;
        traits.make_x_monotone_2_object()(c,std::back_inserter(pieces));
        for (const auto& piece:pieces) {
            const auto* edge=std::get_if<Curve>(&piece);
            if (!edge) throw std::invalid_argument("Degenerate circular boundary curve");
            if (!output.empty() && !output.back().target().equals(edge->source()))
                throw std::invalid_argument("Circular ring edges must be connected in traversal order");
            output.push_back(*edge);
        }
    }
    if (output.empty() || !output.back().target().equals(output.front().source()))
        throw std::invalid_argument("Circular ring is not closed");
    Poly poly(output.begin(),output.end());
    // 计算环方向前执行 CGAL 原生闭环简单性检查，拒绝自交、重叠和自触。
    if (!CGAL::is_simple_polygon(poly,traits))
        throw std::invalid_argument("Circular polygon contour is not simple");
    if (poly.orientation()==CGAL::COLLINEAR) throw std::invalid_argument("Degenerate circular ring orientation");
    if (poly.orientation()!=desired) poly.reverse_orientation();
    return poly;
}

Region read_region(nb::iterable regions,const Traits& traits)
{
    std::vector<Matrix> input;
    for (auto ring:regions) input.push_back(nb::cast<Matrix>(ring));
    if (input.empty()) throw std::invalid_argument("A curved component requires its exterior boundary");
    const auto outer=read_boundary(input[0],CGAL::COUNTERCLOCKWISE,traits);
    std::vector<Poly> holes;
    for (std::size_t i=1;i<input.size();++i) holes.push_back(read_boundary(input[i],CGAL::CLOCKWISE,traits));
    Region region(outer,holes.begin(),holes.end());
    if (!CGAL::is_valid_polygon_with_holes(region,traits))
        throw std::invalid_argument("Invalid circular polygon-with-holes");
    return region;
}

auto write_ring(const Poly& loop,RoundedPoints& rounded)
{
    Eigen::VectorXi kind(loop.size());
    Matrix coords(loop.size(),7);
    Eigen::Index i=0;
    for (auto it=loop.curves_begin();it!=loop.curves_end();++it,++i) {
        const auto a=rounded(it->source()), b=rounded(it->target());
        if (a==b) throw std::overflow_error("Circular boundary arc or segment collapses at float64 precision");
        coords.row(i).head<4>()<<a.first,a.second,b.first,b.second;
        kind(i)=static_cast<int>(it->orientation());
        if (it->is_linear()) coords.row(i).tail<3>().setConstant(std::numeric_limits<double>::quiet_NaN());
        else {
            const auto support=it->supporting_circle();
            const double radius=round_exact(CGAL::make_sqrt(support.squared_radius()));
            if (!(radius>0)) throw std::overflow_error("Circular radius is not representable");
            coords.row(i).tail<3>()<<round_exact(support.center().x()),round_exact(support.center().y()),radius;
        }
    }
    return std::make_tuple(std::move(kind),std::move(coords));
}

nb::list boolean(nb::iterable left,nb::iterable right,int operation)
{
    Traits traits;
    Set a(traits), b(traits);
    for (const auto region:left) a.join(read_region(nb::cast<nb::iterable>(region),traits));
    for (const auto region:right) b.join(read_region(nb::cast<nb::iterable>(region),traits));
    if (operation==0) a.join(b);
    else if (operation==1) a.intersection(b);
    else if (operation==2) a.difference(b);
    else if (operation==3) a.symmetric_difference(b);
    else throw std::invalid_argument("Unknown circular polygon Boolean operation");
    std::vector<Region> result;
    a.polygons_with_holes(std::back_inserter(result));
    RoundedPoints rounded;
    nb::list out;
    for (const auto& piece:result) {
        if (piece.is_unbounded()) throw std::logic_error("Unexpected unbounded circular component");
        nb::list component;
        component.append(nb::cast(write_ring(piece.outer_boundary(),rounded)));
        for (auto h=piece.holes_begin();h!=piece.holes_end();++h) component.append(nb::cast(write_ring(*h,rounded)));
        out.append(std::move(component));
    }
    return out;
}
} // namespace

NB_MODULE(_circular_polygon_boolean_2,m)
{
    m.def("boolean",&boolean,"left"_a,"right"_a,"operation"_a);
}
