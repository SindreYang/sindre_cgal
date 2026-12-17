// CGAL 点集筛选、半径连通簇和输入法线独立定向。
#include "compas.h"
#include <CGAL/cluster_point_set.h>
#include <CGAL/grid_simplify_point_set.h>
#include <CGAL/mst_orient_normals.h>
#include <CGAL/property_map.h>
#include <CGAL/random_simplify_point_set.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using IRows=Eigen::Ref<const compas::RowMatrixXi>;
using Index=Eigen::VectorXi;
using Mat=compas::RowMatrixXd;
using Int=compas::RowMatrixXi;
using Point=compas::Point;
using Vector=compas::Vector;
using Record=std::pair<Point,int>;
using Record_map=CGAL::First_of_pair_property_map<Record>;
constexpr auto limit=(std::numeric_limits<int>::max)();

void validate(Rows points,int minimum)
{
    if (points.cols()!=3 || points.rows()<minimum || points.rows()>limit
        || !points.allFinite() || (points.size() && points.cwiseAbs().maxCoeff()>1e140))
        throw std::invalid_argument("Expected finite Nx3 points with int32 row IDs and usable coordinate scale");
}

Point as_point(Rows points,Eigen::Index i)
{
    return {points(i,0),points(i,1),points(i,2)};
}

std::vector<Record> records(Rows points)
{
    std::vector<Record> result;
    result.reserve(points.rows());
    for (Eigen::Index i=0;i<points.rows();++i)
        result.emplace_back(as_point(points,i),static_cast<int>(i));
    return result;
}

Index grid_indices(Rows points,double spacing,int min_points)
{
    validate(points,0);
    if (!(spacing>0.) || !std::isfinite(spacing) || min_points<1
        || !(points.array()/spacing).isFinite().all())
        throw std::invalid_argument("Expected positive finite grid spacing and positive cell occupancy");
    auto data=records(points);
    if (data.empty()) return Index(0);
    const auto end=CGAL::grid_simplify_point_set(data,spacing,
        CGAL::parameters::point_map(Record_map{}).min_points_per_cell(static_cast<unsigned>(min_points)));
    Index ids(std::distance(data.begin(),end));
    Eigen::Index i=0;
    for (auto it=data.begin();it!=end;++it) ids(i++)=it->second;
    if (ids.size()) std::sort(ids.data(),ids.data()+ids.size());
    return ids;
}

Index random_indices(Rows points,double removed)
{
    validate(points,0);
    if (!std::isfinite(removed) || removed<0. || removed>100.)
        throw std::invalid_argument("removed_percentage must be finite and in [0,100]");
    if (!points.rows()) return Index(0);
    std::vector<int> rows(points.rows());
    std::iota(rows.begin(),rows.end(),0);
    const auto end=CGAL::random_simplify_point_set(rows,removed);
    std::sort(rows.begin(),end);
    Index ids(std::distance(rows.begin(),end));
    for (Eigen::Index i=0;i<ids.size();++i) ids(i)=rows[i];
    return ids;
}

struct Cluster_map {
    using key_type=Record;
    using value_type=std::size_t;
    using reference=value_type&;
    using category=boost::read_write_property_map_tag;

    std::vector<std::size_t>* indices;
    friend reference get(const Cluster_map& m,const Record& e){return (*m.indices)[e.second];}
    friend void put(const Cluster_map& m,const Record& e,value_type label){get(m,e)=label;}
};

std::tuple<Index,Int> clusters(Rows points,double radius,bool adjacency,double factor)
{
    validate(points,0);
    if (radius<0. || radius>1e140 || !std::isfinite(radius)
        || !std::isfinite(factor) || factor<1. || factor>1e10)
        throw std::invalid_argument("Invalid radius or attraction factor");
    if (!points.rows()) return {Index(0),Int(0,2)};
    if (radius==0.) {
        const double diagonal=(points.colwise().maxCoeff()-points.colwise().minCoeff()).norm();
        radius=.01*diagonal;
        if (diagonal==0.) return {Index::Zero(points.rows()),Int(0,2)};
    }
    if (!(radius*radius>0.) || !std::isfinite((radius*factor)*(radius*factor)))
        throw std::invalid_argument("Cluster radius outside usable squared-distance range");
    auto data=records(points);
    std::vector<std::size_t> labels(data.size());
    std::vector<std::pair<std::size_t,std::size_t>> edges;
    const auto parameters=CGAL::parameters::point_map(Record_map{}).neighbor_radius(radius);
    const auto count=adjacency
        ? CGAL::cluster_point_set(data,Cluster_map{&labels},
              parameters.attraction_factor(factor).adjacencies(std::back_inserter(edges)))
        : CGAL::cluster_point_set(data,Cluster_map{&labels},parameters);

    Index ids(points.rows());
    for (Eigen::Index i=0;i<ids.size();++i) {
        if (labels[i]>=count) throw std::runtime_error("CGAL returned an invalid cluster ID");
        ids(i)=static_cast<int>(labels[i]);
    }
    for (auto& [a,b]:edges) {
        if (a>=count || b>=count || a==b) throw std::runtime_error("CGAL returned an invalid cluster edge");
        if (a>b) std::swap(a,b);
    }
    std::sort(edges.begin(),edges.end());
    edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    Int links(edges.size(),2);
    for (std::size_t i=0;i<edges.size();++i) links.row(i)<<int(edges[i].first),int(edges[i].second);
    return {std::move(ids),std::move(links)};
}

std::tuple<Mat,Index> orient_mst(Rows points,Rows normals,int neighbors,double radius,IRows seeds)
{
    validate(points,3);
    if (normals.cols()!=3 || normals.rows()!=points.rows() || !normals.allFinite() || neighbors<2
        || radius<0. || radius>1e140 || !std::isfinite(radius)
        || (radius>0. && radius*radius==0.) || seeds.cols()!=1)
        throw std::invalid_argument("Invalid orientation normals, neighbor count, radius or seeds");
    std::vector<bool> constrained(points.rows());
    for (Eigen::Index i=0;i<seeds.rows();++i) {
        const int id=seeds(i,0);
        if (id<0 || id>=points.rows()) throw std::invalid_argument("MST seed index out of range");
        constrained[id]=true;
    }
    using Entry=std::tuple<Point,Vector,int,bool>;
    std::vector<Entry> data;
    data.reserve(points.rows());
    for (Eigen::Index i=0;i<points.rows();++i) {
        const double scale=normals.row(i).cwiseAbs().maxCoeff();
        if (scale==0.) throw std::invalid_argument("Normals must be nonzero");
        const Eigen::RowVector3d v=(normals.row(i)/scale).normalized();
        data.emplace_back(as_point(points,i),Vector(v.x(),v.y(),v.z()),static_cast<int>(i),bool(constrained[i]));
    }
    const unsigned k=static_cast<unsigned>((std::min)(Eigen::Index(neighbors),points.rows()-1));
    const auto parameters=CGAL::parameters::point_map(CGAL::Nth_of_tuple_property_map<0,Entry>{})
        .normal_map(CGAL::Nth_of_tuple_property_map<1,Entry>{}).neighbor_radius(radius);
    const auto end=seeds.size()?CGAL::mst_orient_normals(data,k,
        parameters.point_is_constrained_map(CGAL::Nth_of_tuple_property_map<3,Entry>{}))
        :CGAL::mst_orient_normals(data,k,parameters);
    Mat out(points.rows(),3);
    Index oriented=Index::Zero(points.rows());
    for (auto it=data.begin();it!=data.end();++it) {
        const auto& [p,v,i,seed]=*it;
        out.row(i)<<v.x(),v.y(),v.z();
        oriented(i)=it<end?1:0;
    }
    if (!out.allFinite()) throw std::runtime_error("Non-finite oriented normals");
    return {std::move(out),std::move(oriented)};
}
}

NB_MODULE(_pointset_modes,m)
{
    m.def("grid_indices",&grid_indices,nb::call_guard<nb::gil_scoped_release>());
    m.def("random_indices",&random_indices,nb::call_guard<nb::gil_scoped_release>());
    m.def("clusters",&clusters,nb::call_guard<nb::gil_scoped_release>());
    m.def("orient_mst",&orient_mst,nb::call_guard<nb::gil_scoped_release>());
}
