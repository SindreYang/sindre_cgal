#include "shape_region_points_common.h"
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_circle_fit_region.h>
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_circle_fit_sorting.h>
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_line_fit_region.h>
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_line_fit_sorting.h>

namespace {
using namespace shape_regions;
using Data=Point_data<2>;
using P=Data::Point_map;
using N=Data::Normal_map;
using Q=Data::Neighbors;

Plain_result detect2(Rows points,Rows normals,int kind,int k,double distance,double angle,int minimum,
                     bool sorted,IRows seeds,bool subset,double min_radius,double max_radius)
{
    if (kind!=0 && kind!=1) throw std::invalid_argument("Expected a 2D line or circle");
    const int floor=kind==0?2:6;
    check_thresholds(distance,angle,minimum,floor);
    check_radii(min_radius,max_radius);
    Data data(points,normals,k,floor);
    auto range=data.indices();
    const auto map=CGAL::parameters::point_map(data.point_map());
    Q neighbors(range,map.k_neighbors((std::min)(std::size_t(k),std::size_t(range.size()))));
    const auto params=map.normal_map(data.normal_map()).maximum_distance(distance)
        .maximum_angle(angle).minimum_region_size(std::size_t(minimum));
    if (kind==0) {
        PS::Least_squares_line_fit_region<K,std::size_t,P,N> region(params);
        auto order=order_seeds<std::size_t>(range,seeds,subset,range.size());
        if (sorted) {
            PS::Least_squares_line_fit_sorting<K,std::size_t,Q,P> sorting(range,neighbors,map);
            sorting.sort();
            order=order_seeds<std::size_t>(sorting.ordered(),seeds,subset,range.size());
        }
        return run(range,order,neighbors,region,3,minimum,format_line);
    }
    using Circle=PS::Least_squares_circle_fit_region<K,std::size_t,P,N>;
    Ready_radial_region<0,Circle,P> region(
        params.minimum_radius(min_radius).maximum_radius(max_radius),data.point_map());
    auto order=order_seeds<std::size_t>(range,seeds,subset,range.size());
    if (sorted) {
        PS::Least_squares_circle_fit_sorting<K,std::size_t,Q,P> sorting(range,neighbors,map);
        sorting.sort();
        order=order_seeds<std::size_t>(sorting.ordered(),seeds,subset,range.size());
    }
    return run(range,order,neighbors,region,3,minimum,[](Matrix& out,std::size_t i,const auto& circle) {
        if (!(circle.radius>0.)) throw std::runtime_error("CGAL fitted a circle without positive radius");
        out.row(i)<<circle.center.x(),circle.center.y(),circle.radius;
    });
}
}

void register_shape_regions_2(nb::module_& m)
{
    m.def("point_regions_2",&detect2,nb::call_guard<nb::gil_scoped_release>());
}
