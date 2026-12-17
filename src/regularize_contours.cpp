// 原生 CGAL 开放折线和闭合轮廓正规化；不调用 OSQP。
#include "compas.h"
#include <CGAL/Polygon_2.h>
#include <CGAL/Shape_regularization/regularize_contours.h>
#include <cmath>
#include <iterator>
#include <limits>
#include <numeric>
#include <tuple>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using K=compas::Kernel;
using Matrix=compas::RowMatrixXd;
using P=K::Point_2;
using Contour=std::vector<P>;
namespace C=CGAL::Shape_regularization::Contours;

template<class Directions>
void snap(const Contour& input,const Directions& directions,bool closed,double offset,Contour& out)
{
    const auto params=CGAL::parameters::maximum_offset(offset);
    if (closed) C::regularize_closed_contour(input,directions,std::back_inserter(out),params);
    else C::regularize_open_contour(input,directions,std::back_inserter(out),params);
}

std::tuple<Matrix,int> apply(Eigen::Ref<const Matrix> rows,bool closed,int method,double max_offset,
    double max_angle,double min_edge,const Matrix& prescribed,bool adjust,int task,int edge_index)
{
    if (rows.cols()!=2 || rows.rows()<(closed?3:2) || rows.rows()>(std::numeric_limits<int>::max)()
        || !rows.allFinite() || method<0 || method>2 || task<0 || task>2)
        throw std::invalid_argument("Expected finite ordered (N,2) contour vertices");
    if (!std::isfinite(max_offset) || max_offset<0.
        || !std::isfinite(max_angle) || max_angle<=0. || max_angle>=45.
        || !std::isfinite(min_edge) || min_edge<0.)
        throw std::invalid_argument("Invalid contour offset, angle or principal edge length");

    const double center_x=std::midpoint(rows.col(0).minCoeff(),rows.col(0).maxCoeff());
    const double center_y=std::midpoint(rows.col(1).minCoeff(),rows.col(1).maxCoeff());
    const Matrix center=rows.rowwise()-Eigen::RowVector2d(center_x,center_y);
    const double scale=center.cwiseAbs().maxCoeff();
    if (!(scale>0. && std::isfinite(scale)))
        throw std::invalid_argument("Contour has no usable extent");
    const double offset=max_offset/scale, edge=min_edge/scale;
    if (!std::isfinite(offset) || !std::isfinite(edge)
        || (max_offset>0. && !std::isnormal(offset)) || (min_edge>0. && !std::isnormal(edge)))
        throw std::invalid_argument("Contour lengths are not representable at the sample scale");

    Contour input,out;
    std::set<P,K::Less_xy_2> unique;
    for (Eigen::Index i=0;i<rows.rows();++i) {
        if (!unique.emplace(center(i,0)/scale,center(i,1)/scale).second)
            throw std::invalid_argument("Contour contains repeated or collapsed vertices");
        input.emplace_back(center(i,0)/scale,center(i,1)/scale);
    }
    CGAL::Orientation direction=CGAL::COLLINEAR;
    if (closed) {
        const CGAL::Polygon_2<K> poly(input.begin(),input.end());
        if (!poly.is_simple() || (direction=poly.orientation())==CGAL::COLLINEAR)
            throw std::invalid_argument("Closed contour must be simple and have nonzero area");
    }
    if (task==2 && (edge_index<0 || edge_index>=rows.rows()-(closed?0:1)))
        throw std::invalid_argument("Contour edge index out of range");
    int count=0;
    const auto process=[&](const auto& directions) {
        count=static_cast<int>(directions.number_of_directions());
        if (!count) throw std::runtime_error("CGAL found no usable contour directions");
        if (task==1) return;
        if (task==2) {
            K::Segment_2 segment(input[edge_index],input[(edge_index+1)%input.size()]);
            directions.orient(static_cast<std::size_t>(edge_index),segment);
            out={segment.source(),segment.target()};
        } else snap(input,directions,closed,offset,out);
    };
    if (method==1) {
        double longest=0.;
        for (std::size_t i=1;i<input.size();++i)
            longest=(std::max)(longest,CGAL::squared_distance(input[i-1],input[i]));
        if (closed) longest=(std::max)(longest,CGAL::squared_distance(input.back(),input.front()));
        if (edge>std::sqrt(longest))
            throw std::invalid_argument("No contour edge meets the principal length threshold");
        // 在 6.2.1 实现中 minimum_length 会乘二后与有效边长比较。
        const C::Multiple_directions_2<K,Contour> directions(input,closed,
            CGAL::parameters::maximum_angle(max_angle).minimum_length(edge/2.).adjust_directions(adjust));
        process(directions);
    } else if (method==0) {
        const C::Longest_direction_2<K,Contour> directions(input,closed);
        process(directions);
    } else {
        if (prescribed.cols()!=2 || prescribed.rows()<1 || prescribed.rows()>256 || !prescribed.allFinite())
            throw std::invalid_argument("Expected 1 to 256 finite 2D principal directions");
        std::vector<K::Direction_2> custom;
        custom.reserve(prescribed.rows());
        for (Eigen::Index i=0;i<prescribed.rows();++i) {
            const double m=prescribed.row(i).cwiseAbs().maxCoeff();
            if (m==0.) throw std::invalid_argument("Principal direction must be nonzero");
            custom.emplace_back(prescribed(i,0)/m,prescribed(i,1)/m);
        }
        const C::User_defined_directions_2<K,Contour> directions(input,closed,custom);
        process(directions);
    }
    if (task==1) return {Matrix(0,2),count};
    if (task==0 && closed && out.size()>1 && out.front()==out.back()) out.pop_back();
    if (out.size()<(task==0 && closed?3u:2u))
        throw std::runtime_error("CGAL produced a collapsed regularized contour");
    Matrix result(out.size(),2);
    Contour rounded;
    unique.clear();
    for (std::size_t i=0;i<out.size();++i) {
        const double x=std::fma(scale,out[i].x(),center_x), y=std::fma(scale,out[i].y(),center_y);
        if (!std::isfinite(x) || !std::isfinite(y) || !unique.emplace(x,y).second)
            throw std::runtime_error("CGAL output vertices coincide or overflow after float64 conversion");
        result.row(i)<<x,y;
        rounded.emplace_back(x,y);
    }
    if (task==0 && closed) {
        const CGAL::Polygon_2<K> poly(rounded.begin(),rounded.end());
        if (!poly.is_simple() || poly.orientation()!=direction)
            throw std::runtime_error("CGAL regularized contour lost validity or orientation");
    }
    return {std::move(result),count};
}

Matrix regularize(Eigen::Ref<const Matrix> rows,bool closed,bool multiple,double max_offset,
                  double max_angle,double min_edge)
{
    return std::get<0>(apply(rows,closed,multiple?1:0,max_offset,max_angle,min_edge,Matrix(0,2),true,0,-1));
}
}

NB_MODULE(_regularize_contours,m)
{
    m.def("regularize",&regularize);
    m.def("directions",&apply,nb::call_guard<nb::gil_scoped_release>());
}
