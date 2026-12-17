#pragma once
#include "compas.h"
#include <CGAL/Shape_detection/Region_growing/Point_set/K_neighbor_query.h>
#include <CGAL/Shape_detection/Region_growing/Region_growing.h>
#include <CGAL/property_map.h>
#include <CGAL/squared_distance_2.h>
#include <CGAL/squared_distance_3.h>
#include <boost/range/irange.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <iterator>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace shape_regions {
namespace SD=CGAL::Shape_detection;
namespace PS=CGAL::Shape_detection::Point_set;
using K=compas::Kernel;
using Matrix=compas::RowMatrixXd;
using Int=compas::RowMatrixXi;
using Rows=Eigen::Ref<const Matrix>;
using IRows=Eigen::Ref<const Int>;
using Index=Eigen::VectorXi;
using Plain_result=std::tuple<Index,Matrix>;
constexpr auto max_index=(std::numeric_limits<int>::max)();

inline void check_thresholds(double distance,double angle,int minimum,int floor)
{
    if (!(distance>=0.) || !std::isfinite(distance*distance) ||
        !std::isfinite(angle) || angle<0. || angle>90. || minimum<floor)
        throw std::invalid_argument("Invalid shape region tolerance, angle, or minimum size");
}

inline void check_radii(double minimum,double maximum)
{
    if (!(minimum>=0.) || !std::isfinite(minimum) || !std::isfinite(maximum)
        || maximum<minimum || maximum>1e140)
        throw std::invalid_argument("Invalid primitive radius range");
}

template<int D>
struct Point_data {
    using Point=std::conditional_t<D==2,K::Point_2,K::Point_3>;
    using Vector=std::conditional_t<D==2,K::Vector_2,K::Vector_3>;
    using Record=std::pair<Point,Vector>;
    using Data=std::vector<Record>;
    using Collection=CGAL::Random_access_property_map<Data>;
    using Point_map=CGAL::Compose_property_map<Collection,CGAL::First_of_pair_property_map<Record>>;
    using Normal_map=CGAL::Compose_property_map<Collection,CGAL::Second_of_pair_property_map<Record>>;
    using Neighbors=PS::K_neighbor_query<K,std::size_t,Point_map>;

    Data data;

    Point_data(Rows p,Rows n,int k,int floor)
    {
        if (p.cols()!=D || p.rows()<floor || p.rows()>max_index || !p.allFinite()
            || p.cwiseAbs().maxCoeff()>1e30 || n.rows()!=p.rows()
            || n.cols()!=D || !n.allFinite() || k<floor)
            throw std::invalid_argument("Expected matching finite point/normal rows and enough bounded neighbors");
        std::set<Point> unique;
        data.reserve(p.rows());
        for (Eigen::Index i=0;i<p.rows();++i) {
            const double scale=n.row(i).cwiseAbs().maxCoeff();
            if (scale==0.) throw std::invalid_argument("Input normal must be nonzero");
            const auto unit=(n.row(i)/scale).normalized().eval();
            if constexpr (D==2)
                data.emplace_back(Point(p(i,0),p(i,1)),Vector(unit(0),unit(1)));
            else
                data.emplace_back(Point(p(i,0),p(i,1),p(i,2)),Vector(unit(0),unit(1),unit(2)));
            if (!unique.insert(data.back().first).second)
                throw std::invalid_argument("Region growing requires distinct positions");
        }
    }

    Point_map point_map(){return Point_map(CGAL::make_random_access_property_map(data));}
    Normal_map normal_map(){return Normal_map(CGAL::make_random_access_property_map(data));}
    auto indices(){return boost::irange<std::size_t>(0,data.size());}
};

// Upstream's traversal may ask about a radius as soon as a region reaches six
// points, before invoking update(). Keep a verified native model separate from
// those not-yet-fitted states, and never normalize the zero radial vector.
template<int Kind, class Native, class Map>
struct Ready_radial_region : Native {
    using Region=typename Native::Region;
    using Item=typename Native::Item;
    using Primitive=typename Native::Primitive;

    Map points;
    std::optional<Primitive> model;
    bool attempted=false;

    template<class Parameters>
    Ready_radial_region(const Parameters& params, Map map) : Native(params),points(map) {}

    bool update(const Region& region)
    {
        model.reset();
        attempted=region.size()>=6;
        if (!attempted) return true;
        if constexpr (Kind==0) {
            const auto [r,c]=Native::get_circle(region);
            if (!valid_radius(r) || !std::isfinite(c.x()) || !std::isfinite(c.y())) return false;
        } else if constexpr (Kind==1) {
            const auto [r,c]=Native::get_sphere(region);
            if (!valid_radius(r) || !std::isfinite(c.x()) || !std::isfinite(c.y()) || !std::isfinite(c.z()))
                return false;
        } else {
            const auto [r,axis]=Native::get_cylinder(region);
            if (!valid_radius(r)) return false;
            const auto v=axis.to_vector();
            const auto p=axis.point(0);
            const auto len=v.squared_length();
            if (!(len>0.) || !std::isfinite(len) || !std::isfinite(p.x())
                || !std::isfinite(p.y()) || !std::isfinite(p.z())) return false;
        }
        if (!Native::update(region)) return false;
        model.emplace(Native::primitive());
        return true;
    }

    bool is_part_of_region(Item query,const Region& region) const
    {
        if (region.size()<6) return true;
        if (!attempted && !const_cast<Ready_radial_region*>(this)->update(region)) return false;
        if (!model) return false;
        const auto& point=get(points,query);
        double radial_squared=0.;
        if constexpr (Kind==0) radial_squared=CGAL::squared_distance(point,model->center);
        else if constexpr (Kind==1) radial_squared=CGAL::squared_distance(point,model->center());
        else radial_squared=CGAL::squared_distance(point,model->axis);
        if (!(radial_squared>0.) || !std::isfinite(radial_squared)) return false;
        return Native::is_part_of_region(query,region);
    }

    bool is_valid_region(const Region& region) const
    {
        return model.has_value() && Native::is_valid_region(region);
    }

private:
    static bool valid_radius(double radius){return radius>0. && radius<=1e140;}
};

template<class Item, class Range>
std::vector<Item> order_seeds(const Range& order,IRows seed_ids,bool limit,std::size_t count)
{
    if (seed_ids.cols()!=1) throw std::invalid_argument("Expected one seed index column");
    if (!limit) return {order.begin(),order.end()};
    std::vector<bool> selected(count);
    for (Eigen::Index i=0;i<seed_ids.rows();++i) {
        const int id=seed_ids(i,0);
        if (id<0 || std::size_t(id)>=count || selected[id])
            throw std::invalid_argument("Seed indices must be distinct and in range");
        selected[id]=true;
    }
    std::vector<Item> output;
    output.reserve(seed_ids.rows());
    for (const auto i:order) if (selected[std::size_t(i)]) output.push_back(i);
    return output;
}

template<class Neighbors,class Region,class Range,class Formatter,class Item>
Plain_result run(const Range& input,std::vector<Item>& seeds,Neighbors& neighbors,Region& region,
                 int columns,int minimum,Formatter format)
{
    using Detector=SD::Region_growing<Neighbors,Region>;
    Index labels=Index::Constant(input.size(),-1);
    if (seeds.empty() || input.size()<std::size_t(minimum)) return {std::move(labels),Matrix(0,columns)};
    Detector detector(input,seeds,neighbors,region);
    std::vector<typename Detector::Primitive_and_region> found;
    detector.detect(std::back_inserter(found));
    Matrix primitives(found.size(),columns);
    for (std::size_t i=0;i<found.size();++i) {
        format(primitives,i,found[i].first);
        for (const auto item:found[i].second) {
            const std::size_t id=std::size_t(item);
            if (id>=std::size_t(labels.size()) || labels(id)!=-1)
                throw std::runtime_error("CGAL produced invalid region membership");
            labels(id)=static_cast<int>(i);
        }
    }
    if (!primitives.allFinite()) throw std::runtime_error("CGAL produced non-finite region parameters");
    return {std::move(labels),std::move(primitives)};
}

inline void format_line(Matrix& out,std::size_t i,const K::Line_2& line)
{
    const double norm=std::hypot(line.a(),line.b());
    if (!(norm>0.) || !std::isfinite(norm)) throw std::runtime_error("CGAL fitted a degenerate line");
    out.row(i)<<line.a()/norm,line.b()/norm,line.c()/norm;
}

inline void format_plane(Matrix& out,std::size_t i,const K::Plane_3& plane)
{
    const double norm=std::hypot(plane.a(),plane.b(),plane.c());
    if (!(norm>0.) || !std::isfinite(norm)) throw std::runtime_error("CGAL fitted a degenerate plane");
    out.row(i)<<plane.a()/norm,plane.b()/norm,plane.c()/norm,plane.d()/norm;
}
} // namespace shape_regions
