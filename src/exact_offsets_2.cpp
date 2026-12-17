// 原生精确代数圆盘外偏移/内缩；CORE 局部启用，不扩大基础内核依赖。
#include "compas.h"
#include "core_binary_rational.h"
#include "exact_curve_rounding.h"
#include <CGAL/Arr_conic_traits_2.h>
#include <CGAL/Boolean_set_operations_2/Gps_polygon_validation.h>
#include <CGAL/Cartesian.h>
#include <CGAL/Gps_segment_traits_2.h>
#include <CGAL/Polygon_convex_decomposition_2.h>
#include <CGAL/offset_polygon_2.h>
#include <nanobind/stl/vector.h>
#include <tuple>
#include <map>
#include <limits>

namespace {
using core_number::binary_rational;
using AlgebraicTraits=core_number::Traits;
using Rational=AlgebraicTraits::Rational;
using Exact=AlgebraicTraits::Algebraic;
using RationalKernel=CGAL::Cartesian<Rational>;
using AlgebraicKernel=CGAL::Cartesian<Exact>;
using Conic=CGAL::Arr_conic_traits_2<RationalKernel,AlgebraicKernel,AlgebraicTraits>;
using Gps=CGAL::Gps_traits_2<Conic>;
using Ring=CGAL::Polygon_2<RationalKernel>;
using Region=CGAL::Polygon_with_holes_2<RationalKernel>;
using Matrix=compas::RowMatrixXd;
using RegionRows=std::vector<Matrix>;
using Loop=std::tuple<Eigen::VectorXi,Matrix>;
using Component=std::vector<Loop>;
using Point=Conic::Point_2;
using Seen=std::map<std::pair<double,double>,Point>;

double finite(const Exact& value)
{
    const auto out=exact_curve::rounded<Exact>(value);
    if (!std::isfinite(out)) throw std::overflow_error("Exact curved coordinate exceeds float64");
    return out;
}

Ring read_ring(const Matrix& rows,CGAL::Orientation required)
{
    if (rows.rows()<3 || rows.cols()!=2 || !rows.allFinite())
        throw std::invalid_argument("Expected a finite (N,2) simple ring");
    Ring ring;
    for (Eigen::Index i=0;i<rows.rows();++i) {
        const RationalKernel::Point_2 point(binary_rational(rows(i,0)),binary_rational(rows(i,1)));
        if (ring.is_empty() || point!=ring[ring.size()-1]) ring.push_back(point);
    }
    if (ring.size()>1 && ring[0]==ring[ring.size()-1]) ring.erase(ring.vertices_end()-1);
    if (ring.size()<3 || !ring.is_simple() || ring.orientation()==CGAL::COLLINEAR)
        throw std::invalid_argument("Exact disk offset requires a simple nondegenerate ring");
    if (ring.orientation()!=required) ring.reverse_orientation();
    return ring;
}

Region read_region(const RegionRows& rows)
{
    if (rows.empty()) throw std::invalid_argument("Missing outer ring for exact disk offset");
    const auto exterior=read_ring(rows[0],CGAL::COUNTERCLOCKWISE);
    std::vector<Ring> holes;
    for (std::size_t i=1;i<rows.size();++i) holes.push_back(read_ring(rows[i],CGAL::CLOCKWISE));
    Region region(exterior,holes.begin(),holes.end());
    if (!CGAL::is_valid_polygon_with_holes(region,CGAL::Gps_segment_traits_2<RationalKernel>{}))
        throw std::invalid_argument("Invalid exact disk-offset polygon with holes");
    return region;
}

std::pair<double,double> round_point(const Point& point,Seen& seen)
{
    const auto item=std::make_pair(finite(point.x()),finite(point.y()));
    const auto [it,inserted]=seen.emplace(item,point);
    if (!inserted && it->second!=point)
        throw std::overflow_error("Distinct exact arc vertices coincide at float64 precision");
    return item;
}

Loop export_loop(Gps::Polygon_2 ring,CGAL::Orientation desired,Seen& seen)
{
    if (ring.size()==0 || ring.orientation()==CGAL::COLLINEAR)
        throw std::runtime_error("CGAL returned a degenerate exact offset ring");
    if (ring.orientation()!=desired) ring.reverse_orientation();
    Eigen::VectorXi kinds(ring.size());
    Matrix geometry(ring.size(),7);
    Eigen::Index i=0;
    for (auto it=ring.curves_begin();it!=ring.curves_end();++it,++i) {
        const auto begin=round_point(it->source(),seen), end=round_point(it->target(),seen);
        if (begin==end) throw std::overflow_error("Exact offset edge collapses at float64 precision");
        geometry.row(i).head<4>()<<begin.first,begin.second,end.first,end.second;
        kinds(i)=static_cast<int>(it->orientation());
        if (it->orientation()==CGAL::COLLINEAR) {
            geometry.row(i).tail<3>().setConstant(std::numeric_limits<double>::quiet_NaN());
            continue;
        }
        if (it->r()==0 || it->r()!=it->s() || it->t()!=0)
            throw std::runtime_error("An exact disk-offset arc is not circular");
        const Rational r(it->r()), u(it->u()), v(it->v()), w(it->w());
        const Rational cx=-u/(Rational(2)*r), cy=-v/(Rational(2)*r);
        const Rational radius2=cx*cx+cy*cy-w/r;
        if (!(radius2>Rational(0))) throw std::runtime_error("Nonpositive exact disk-offset circle radius");
        const double radius=finite(CGAL::sqrt(Exact(radius2)));
        if (!(radius>0)) throw std::overflow_error("Exact disk-offset circle radius collapses at float64 precision");
        geometry.row(i).tail<3>()<<finite(Exact(cx)),finite(Exact(cy)),radius;
    }
    for (Eigen::Index j=0;j<geometry.rows();++j)
        if (geometry.row(j).segment<2>(2)!=geometry.row((j+1)%geometry.rows()).head<2>())
            throw std::runtime_error("CGAL output conic boundary is not closed and ordered");
    return {std::move(kinds),std::move(geometry)};
}

std::vector<Component> exact_offset(const RegionRows& rows,double radius,int mode)
{
    if (!(radius>0) || !std::isfinite(radius))
        throw std::invalid_argument("Exact disk radius must be finite and positive");
    if (mode<0 || mode>2) throw std::invalid_argument("Unknown exact offset mode");
    const auto region=read_region(rows);
    const auto qp=binary_rational(radius);
    const Conic traits;
    std::vector<Component> out;
    Seen seen;
    if (mode!=0 && region.number_of_holes()!=0)
        throw std::invalid_argument("Exact inset/decomposition offset accepts one simple exterior ring");
    if (mode==1) {
        std::vector<Gps::Polygon_2> pieces;
        CGAL::inset_polygon_2(region.outer_boundary(),qp,traits,std::back_inserter(pieces));
        for (auto& piece:pieces)
            out.push_back(Component{export_loop(std::move(piece),CGAL::COUNTERCLOCKWISE,seen)});
    } else {
        const auto result=mode==2?CGAL::offset_polygon_2(region.outer_boundary(),qp,
                  CGAL::Hertel_Mehlhorn_convex_decomposition_2<RationalKernel>{},traits):
            CGAL::offset_polygon_2(region,qp,traits);
        if (result.is_unbounded()) throw std::runtime_error("Unexpected unbounded exact disk offset");
        Component group{export_loop(result.outer_boundary(),CGAL::COUNTERCLOCKWISE,seen)};
        for (auto it=result.holes_begin();it!=result.holes_end();++it)
            group.push_back(export_loop(*it,CGAL::CLOCKWISE,seen));
        out.push_back(std::move(group));
    }
    return out;
}
} // namespace

NB_MODULE(_exact_offsets_2,m)
{
    m.def("offset",&exact_offset,"rings"_a,"radius"_a,"mode"_a);
}
