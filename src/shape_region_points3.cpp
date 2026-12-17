#include "shape_region_points_common.h"
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_cylinder_fit_region.h>
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_cylinder_fit_sorting.h>
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_plane_fit_region.h>
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_plane_fit_sorting.h>
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_sphere_fit_region.h>
#include <CGAL/Shape_detection/Region_growing/Point_set/Least_squares_sphere_fit_sorting.h>

namespace {
using namespace shape_regions;
using Data=Point_data<3>;
using P=Data::Point_map;
using N=Data::Normal_map;
using Q=Data::Neighbors;
using Plane_sort=PS::Least_squares_plane_fit_sorting<K,std::size_t,Q,P,N>;

Plain_result detect3(Rows points,Rows normals,int kind,int k,double distance,double angle,int minimum,
                     bool sorted,IRows seeds,bool subset,double min_radius,double max_radius)
{
    if (kind<0 || kind>2) throw std::invalid_argument("Expected a plane, sphere or cylinder");
    const int floor=kind==0?3:6;
    check_thresholds(distance,angle,minimum,floor);
    check_radii(min_radius,max_radius);
    Data data(points,normals,k,floor);
    auto range=data.indices();
    const auto map=CGAL::parameters::point_map(data.point_map());
    Q neighbors(range,map.k_neighbors((std::min)(std::size_t(k),std::size_t(range.size()))));
    const auto with_normals=map.normal_map(data.normal_map());
    const auto params=with_normals.maximum_distance(distance)
        .maximum_angle(angle).minimum_region_size(std::size_t(minimum));
    auto order=order_seeds<std::size_t>(range,seeds,subset,range.size());
    if (kind==0) {
        PS::Least_squares_plane_fit_region<K,std::size_t,P,N> region(params);
        if (sorted) {
            Plane_sort sorting(range,neighbors,with_normals);
            sorting.sort();
            order=order_seeds<std::size_t>(sorting.ordered(),seeds,subset,range.size());
        }
        return run(range,order,neighbors,region,4,minimum,format_plane);
    }
    const auto with_radii=params.minimum_radius(min_radius).maximum_radius(max_radius);
    if (kind==1) {
        using Sphere=PS::Least_squares_sphere_fit_region<K,std::size_t,P,N>;
        Ready_radial_region<1,Sphere,P> region(with_radii,data.point_map());
        if (sorted) {
            PS::Least_squares_sphere_fit_sorting<K,std::size_t,Q,P> sorting(range,neighbors,map);
            sorting.sort();
            order=order_seeds<std::size_t>(sorting.ordered(),seeds,subset,range.size());
        }
        return run(range,order,neighbors,region,4,minimum,[](Matrix& out,std::size_t i,const auto& sphere) {
            const double r=std::sqrt(sphere.squared_radius());
            if (!(r>0.)) throw std::runtime_error("CGAL fitted a sphere without positive radius");
            out.row(i)<<sphere.center().x(),sphere.center().y(),sphere.center().z(),r;
        });
    }
    using Cylinder=PS::Least_squares_cylinder_fit_region<K,std::size_t,P,N>;
    Ready_radial_region<2,Cylinder,P> region(with_radii,data.point_map());
    if (sorted) {
        PS::Least_squares_cylinder_fit_sorting<K,std::size_t,Q,P,N> sorting(range,neighbors,with_normals);
        sorting.sort();
        order=order_seeds<std::size_t>(sorting.ordered(),seeds,subset,range.size());
    }
    return run(range,order,neighbors,region,7,minimum,[](Matrix& out,std::size_t i,const auto& cylinder) {
        const auto p=cylinder.axis.point(0);
        const auto v=cylinder.axis.to_vector();
        const double norm=std::hypot(v.x(),v.y(),v.z());
        if (!(norm>0.) || !std::isfinite(norm) || !(cylinder.radius>0.))
            throw std::runtime_error("CGAL fitted a degenerate cylinder");
        out.row(i)<<p.x(),p.y(),p.z(),v.x()/norm,v.y()/norm,v.z()/norm,cylinder.radius;
    });
}

std::tuple<Index,double,double> plane_stats(Rows points,Rows normals,int k)
{
    Data data(points,normals,k,3);
    auto range=data.indices();
    const auto map=CGAL::parameters::point_map(data.point_map());
    Q neighbors(range,map.k_neighbors((std::min)(std::size_t(k),std::size_t(range.size()))));
    Plane_sort sorting(range,neighbors,map.normal_map(data.normal_map()));
    sorting.sort();
    const auto& order=sorting.ordered();
    Index ids(order.size());
    for (std::size_t i=0;i<order.size();++i) ids(i)=static_cast<int>(order[i]);
    const double mean_distance=sorting.mean_distance(),mean_deviation=sorting.mean_deviation();
    if (!std::isfinite(mean_distance) || !std::isfinite(mean_deviation))
        throw std::runtime_error("CGAL returned a non-finite plane fit statistic");
    return {std::move(ids),mean_distance,mean_deviation};
}
}

void register_shape_regions_3(nb::module_& m)
{
    m.def("point_regions_3",&detect3,nb::call_guard<nb::gil_scoped_release>());
    m.def("plane_fit_statistics",&plane_stats,nb::call_guard<nb::gil_scoped_release>());
}
