// CGAL 扫描线法线定向和按已标定平面重采样。
#include "compas.h"
#include <CGAL/linear_least_squares_fitting_3.h>
#include <CGAL/property_map.h>
#include <CGAL/scanline_orient_normals.h>
#include <CGAL/structure_point_set.h>
#include <boost/property_map/property_map.hpp>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K=compas::Kernel;
using Mat=compas::RowMatrixXd;
using Rows=Eigen::Ref<const Mat>;
using IRows=Eigen::Ref<const compas::RowMatrixXi>;
using Point=K::Point_3;
using Vector=K::Vector_3;
constexpr auto max_rows=(std::numeric_limits<int>::max)();

void validate(Rows points,Rows normals,int min_rows)
{
    if (points.cols()!=3 || points.rows()<min_rows || points.rows()>max_rows
        || !points.allFinite() || points.cwiseAbs().maxCoeff()>1e60
        || normals.rows()!=points.rows() || normals.cols()!=3 || !normals.allFinite())
        throw std::invalid_argument("Expected finite Nx3 points and matching normals");
}

Vector unit_normal(Rows normals,Eigen::Index i)
{
    const double scale=normals.row(i).cwiseAbs().maxCoeff();
    if (scale==0.) throw std::invalid_argument("Normals must be nonzero");
    const Eigen::RowVector3d v=(normals.row(i)/scale).normalized();
    return {v.x(),v.y(),v.z()};
}

Mat orient_scanline(Rows points,Rows normals,IRows ids,Rows angles)
{
    validate(points,normals,3);
    const auto n=points.rows();
    if (ids.cols()!=1 || (ids.rows()!=0 && ids.rows()!=n)
        || angles.cols()!=1 || (angles.rows()!=0 && angles.rows()!=n)
        || !angles.allFinite() || (angles.size() && angles.cwiseAbs().maxCoeff()>180.))
        throw std::invalid_argument("Expected matching scanline IDs and scan angles in [-180,180]");
    using Sample=std::tuple<Point,Vector,int,double>;
    std::vector<Sample> samples;
    samples.reserve(n);
    for (Eigen::Index i=0;i<n;++i)
        samples.emplace_back(Point(points(i,0),points(i,1),points(i,2)),unit_normal(normals,i),
                             ids.rows()?ids(i,0):0,angles.rows()?angles(i,0):0.);
    const CGAL::Nth_of_tuple_property_map<0,Sample> point_map;
    const CGAL::Nth_of_tuple_property_map<1,Sample> normal_map;
    const CGAL::Nth_of_tuple_property_map<2,Sample> id_map;
    const CGAL::Nth_of_tuple_property_map<3,Sample> angle_map;
    const auto box=(points.colwise().maxCoeff()-points.colwise().minCoeff()).eval();
    const double cut=.05*CGAL::approximate_sqrt(box.x()*box.x()+box.y()*box.y()+box.z()*box.z());
    if (!(cut>0.) || !std::isfinite(cut))
        throw std::invalid_argument("Scanlines have no usable coordinate extent");
    // 用上游相同的断线规则检查每一段，拒绝未定义的水平/垂直基或单点段。
    const auto check_line=[&](auto begin,auto end) {
        if (end-begin<3) throw std::invalid_argument("A scanline segment has fewer than three points");
        std::vector<Point> sites;
        sites.reserve(end-begin);
        for (auto it=begin;it!=end;++it) sites.push_back(get(point_map,*it));
        const Vector chord(sites.front(),sites.back());
        if (!(chord.x()*chord.x()+chord.y()*chord.y()>1e-250))
            throw std::invalid_argument("A scanline lacks a nonzero horizontal direction");
        K::Line_3 line;
        K::Plane_3 plane;
        CGAL::linear_least_squares_fitting_3(sites.begin(),sites.end(),line,CGAL::Dimension_tag<0>());
        CGAL::linear_least_squares_fitting_3(sites.begin(),sites.end(),plane,CGAL::Dimension_tag<0>());
        const auto dir=line.to_vector();
        const Vector horizontal(dir.x(),dir.y(),0.);
        const auto up=CGAL::cross_product(horizontal,plane.orthogonal_vector());
        if (!(horizontal.squared_length()>1e-250) || !(up.squared_length()>1e-250)
            || !std::isfinite(up.squared_length()))
            throw std::invalid_argument("Cannot orient a degenerate scanline");
    };
    namespace scan=CGAL::Point_set_processing_3::internal;
    auto begin=samples.begin();
    for (auto it=samples.begin();it!=samples.end();++it) {
        const bool split=(it!=samples.begin() &&
            CGAL::squared_distance(get(point_map,*(it-1)),get(point_map,*it))>cut*cut)
            || (ids.rows()?scan::is_end_of_scanline(begin,it,point_map,id_map,CGAL::Tag_false{})
                         :scan::is_end_of_scanline(begin,it,point_map,id_map,CGAL::Tag_true{}));
        if (split) {
            check_line(begin,it);
            begin=it;
        }
    }
    check_line(begin,samples.end());
    const auto parameters=CGAL::parameters::point_map(point_map).normal_map(normal_map);
    if (ids.rows() && angles.rows())
        CGAL::scanline_orient_normals(samples,parameters.scanline_id_map(id_map).scan_angle_map(angle_map));
    else if (ids.rows())
        CGAL::scanline_orient_normals(samples,parameters.scanline_id_map(id_map));
    else if (angles.rows())
        CGAL::scanline_orient_normals(samples,parameters.scan_angle_map(angle_map));
    else
        CGAL::scanline_orient_normals(samples,parameters);

    Mat result(n,3);
    for (Eigen::Index i=0;i<n;++i) {
        const auto& v=std::get<1>(samples[i]);
        result.row(i)<<v.x(),v.y(),v.z();
    }
    if (!result.allFinite()) throw std::runtime_error("CGAL returned non-finite scanline normals");
    return result;
}

std::tuple<Mat,Mat> structure(Rows points,Rows normals,Rows equations,IRows labels,double epsilon,double factor)
{
    validate(points,normals,3);
    if (equations.cols()!=4 || equations.rows()<1 || equations.rows()>128 || !equations.allFinite()
        || labels.rows()!=points.rows() || labels.cols()!=1 || !std::isfinite(epsilon)
        || epsilon<1e-100 || epsilon>1e70 || !std::isfinite(factor) || factor<=0. || factor>1e4)
        throw std::invalid_argument("Invalid planes, assignment rows, epsilon, or attraction factor");

    using Item=std::pair<Point,Vector>;
    std::vector<K::Plane_3> planes;
    for (Eigen::Index i=0;i<equations.rows();++i) {
        const Eigen::RowVector3d abc=equations.row(i).head<3>();
        const double scale=abc.cwiseAbs().maxCoeff();
        if (scale==0.) throw std::invalid_argument("A plane has zero normal");
        const Eigen::RowVector3d first=abc/scale;
        const double length=first.norm();
        const Eigen::RowVector3d unit=first/length;
        const double d=(equations(i,3)/scale)/length;
        if (!std::isfinite(d) || std::abs(d)>1e70)
            throw std::invalid_argument("A plane offset is outside the usable range");
        planes.emplace_back(unit.x(),unit.y(),unit.z(),d);
    }

    std::vector<int> assignment(points.rows());
    std::vector<std::vector<Point>> per_plane(planes.size());
    std::vector<Item> data;
    data.reserve(points.rows());
    for (Eigen::Index i=0;i<points.rows();++i) {
        const int label=labels(i,0);
        if (label<-1 || label>=equations.rows()) throw std::invalid_argument("Plane label out of range");
        const Point p(points(i,0),points(i,1),points(i,2));
        assignment[i]=label;
        data.emplace_back(p,unit_normal(normals,i));
        if (label>=0) per_plane[label].push_back(planes[label].projection(p));
    }
    // 原生曲面结构算法按各平面投影跨度分配密集网格；预检保守合计上限。
    double cells=0.;
    const double grid=epsilon*(std::sqrt(2.)-.001);
    for (const auto& sites:per_plane) {
        if (sites.size()<3) throw std::invalid_argument("Each plane needs at least three assigned points");
        const auto first=std::find_if(sites.begin()+1,sites.end(),[&](const Point& p){return p!=sites.front();});
        if (first==sites.end()
            || std::none_of(first+1,sites.end(),[&](const Point& p){return !CGAL::collinear(sites.front(),*first,p);}))
            throw std::invalid_argument("Each plane needs non-collinear projected samples");
        const auto b=CGAL::bbox_3(sites.begin(),sites.end());
        const double span=std::hypot(b.xmax()-b.xmin(),b.ymax()-b.ymin(),b.zmax()-b.zmin());
        const double side=std::ceil(span/grid)+1.;
        cells+=side*side;
        if (!std::isfinite(cells) || cells>2000000.)
            throw std::overflow_error("Structured point set grid budget exceeded");
    }

    std::vector<Item> out;
    const auto map=boost::make_iterator_property_map(assignment.cbegin(),boost::typed_identity_property_map<std::size_t>{});
    CGAL::structure_point_set(data,planes,std::back_inserter(out),epsilon,
        CGAL::parameters::point_map(CGAL::First_of_pair_property_map<Item>{})
        .normal_map(CGAL::Second_of_pair_property_map<Item>{})
        .plane_index_map(map).attraction_factor(factor));
    if (out.size()>std::size_t(max_rows)) throw std::overflow_error("Too many structured samples");
    Mat p(out.size(),3),n(out.size(),3);
    for (std::size_t i=0;i<out.size();++i) {
        const auto& [x,y]=out[i];
        p.row(i)<<x.x(),x.y(),x.z();
        n.row(i)<<y.x(),y.y(),y.z();
    }
    if (!p.allFinite() || !n.allFinite()) throw std::runtime_error("CGAL returned a non-finite structured point");
    return {std::move(p),std::move(n)};
}
}

NB_MODULE(_pointset_structure,m)
{
    m.def("orient_scanline",&orient_scanline,nb::call_guard<nb::gil_scoped_release>());
    m.def("structure_planes",&structure,nb::call_guard<nb::gil_scoped_release>());
}
