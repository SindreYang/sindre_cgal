#include "shape_region_points_common.h"
#include <CGAL/Shape_detection/Region_growing/Segment_set/Least_squares_line_fit_region.h>
#include <CGAL/Shape_detection/Region_growing/Segment_set/Least_squares_line_fit_sorting.h>
#include <CGAL/Shape_detection/Region_growing/Segment_set/Line_segment_region.h>
#include <CGAL/Shape_detection/Region_growing/Segment_set/Segment_length_sorting.h>
#include <array>
#include <CGAL/squared_distance_2.h>

namespace {
using namespace shape_regions;
namespace SS=CGAL::Shape_detection::Segment_set;
using Item=std::size_t;
using Segments=std::vector<K::Segment_2>;
using Segment_map=CGAL::Random_access_property_map<Segments>;

struct Endpoints_neighbors {
    using Item=std::size_t;
    std::vector<std::vector<Item>> incident;
    std::vector<std::array<int,2>> pairs;

    void operator()(const Item& edge,std::vector<Item>& result) const
    {
        result.clear();
        for (const auto v:pairs[edge])
            for (const auto candidate:incident[v])
                if (candidate!=edge) result.push_back(candidate);
        std::sort(result.begin(),result.end());
        result.erase(std::unique(result.begin(),result.end()),result.end());
    }
};

Plain_result segment_lines(Rows vertices,IRows segments,double distance,double angle,int minimum,
                           bool seed_line,int sort_mode,IRows seeds,bool subset)
{
    check_thresholds(distance,angle,minimum,1);
    if (vertices.cols()!=2 || vertices.rows()>max_index || !vertices.allFinite()
        || (vertices.size() && vertices.cwiseAbs().maxCoeff()>1e50) || segments.cols()!=2
        || segments.rows()>max_index || sort_mode<0 || sort_mode>2)
        throw std::invalid_argument("Expected finite 2D vertices, Nx2 segment indices and a valid sort mode");
    const auto range=boost::irange<Item>(0,segments.rows());
    auto order=order_seeds<Item>(range,seeds,subset,range.size());
    Endpoints_neighbors neighbors;
    neighbors.incident.resize(vertices.rows());
    neighbors.pairs.reserve(segments.rows());
    Segments geometry;
    geometry.reserve(segments.rows());
    std::set<std::pair<int,int>> unique;
    for (Eigen::Index i=0;i<segments.rows();++i) {
        const int a=segments(i,0),b=segments(i,1);
        if (a<0 || b<0 || a>=vertices.rows() || b>=vertices.rows() || a==b
            || !unique.emplace(std::min(a,b),std::max(a,b)).second)
            throw std::invalid_argument("Duplicate, degenerate or out-of-range segment");
        K::Point_2 p(vertices(a,0),vertices(a,1)),q(vertices(b,0),vertices(b,1));
        const double length=CGAL::squared_distance(p,q);
        if (!(length>0.) || !std::isfinite(length))
            throw std::invalid_argument("Segment length outside usable float64 range");
        geometry.emplace_back(p,q);
        neighbors.pairs.push_back({a,b});
        neighbors.incident[a].push_back(i);
        neighbors.incident[b].push_back(i);
    }
    if (!segments.rows() || order.empty() || segments.rows()<minimum)
        return {Index::Constant(segments.rows(),-1),Matrix(0,3)};
    const auto map=CGAL::parameters::segment_map(CGAL::make_random_access_property_map(geometry));
    if (sort_mode==1) {
        SS::Least_squares_line_fit_sorting<K,Item,Endpoints_neighbors,Segment_map> sorting(range,neighbors,map);
        sorting.sort();
        order=order_seeds<Item>(sorting.ordered(),seeds,subset,range.size());
    } else if (sort_mode==2) {
        SS::Segment_length_sorting<K,Item,Segment_map> sorting(range,map);
        sorting.sort();
        order=order_seeds<Item>(sorting.ordered(),seeds,subset,range.size());
    }
    const auto params=map.maximum_distance(distance).maximum_angle(angle).minimum_region_size(std::size_t(minimum));
    if (seed_line) {
        SS::Line_segment_region<K,Item,Segment_map> region(params);
        return run(range,order,neighbors,region,3,minimum,format_line);
    }
    SS::Least_squares_line_fit_region<K,Item,Segment_map> region(params);
    return run(range,order,neighbors,region,3,minimum,format_line);
}
}

void register_shape_regions_segments(nb::module_& m)
{
    m.def("segment_lines",&segment_lines,nb::call_guard<nb::gil_scoped_release>());
}
