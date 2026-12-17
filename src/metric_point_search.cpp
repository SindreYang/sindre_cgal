// Native weighted and set-reference KD distance with runtime dimension.
#include "compas.h"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Euclidean_distance_sphere_point.h>
#include <CGAL/Incremental_neighbor_search.h>
#include <CGAL/Manhattan_distance_iso_box_point.h>
#include <CGAL/Search_traits_adapter.h>
#include <CGAL/Search_traits_d.h>
#include <CGAL/Weighted_Minkowski_distance.h>
#include <CGAL/property_map.h>
#include <algorithm>
#include <cmath>

namespace {
using K=CGAL::Cartesian_d<double>;
using P=K::Point_d;
using Entry=std::pair<P,int>;
using Map=CGAL::First_of_pair_property_map<Entry>;
using Base=CGAL::Search_traits_d<K>;
using Search_traits=CGAL::Search_traits_adapter<Entry,Map,Base>;
using Splitter=CGAL::Sliding_midpoint<Search_traits>;
using Tree=CGAL::Kd_tree<Search_traits,Splitter,CGAL::Tag_false,CGAL::Tag_false>;
using Matrix=compas::RowMatrixXd;
using Rows=Eigen::Ref<const Matrix>;
using V=Eigen::VectorXd;
using Output=std::tuple<compas::RowMatrixXi,Matrix>;
using Weighted=CGAL::Weighted_Minkowski_distance<Base>;

template<class T>
using Adapted=CGAL::Distance_adapter<Entry,Map,T>;

struct Box_traits:Base {
    struct Iso_box_d {P lower,upper;};
    struct Construct_min_vertex_d {
        P operator()(const Iso_box_d& b) const {return b.lower;}
    };
    struct Construct_max_vertex_d {
        P operator()(const Iso_box_d& b) const {return b.upper;}
    };
};

struct Ball_traits:Base {
    // Only center and square radius are required by the native distance,
    // so do not fit an auxiliary d-dimensional sphere to artificial samples.
    struct Sphere_d {P center;double radius_squared;};
    struct Construct_center_d {
        P operator()(const Sphere_d& s) const {return s.center;}
    };
    struct Compute_squared_radius_d {
        double operator()(const Sphere_d& s) const {return s.radius_squared;}
    };
};

using Manhattan_box=CGAL::Manhattan_distance_iso_box_point<Box_traits>;
using Sphere_score=CGAL::Euclidean_distance_sphere_point<Ball_traits>;

void check_points(Rows points,int dimensions,Eigen::Index limit)
{
    if (points.cols()!=dimensions || points.rows()>limit || !points.allFinite())
        throw std::invalid_argument("Expected finite point rows of the configured dimension");
    for (Eigen::Index i=0;i<points.rows();++i) {
        for (int j=0;j<dimensions;++j) {
            const auto x=std::abs(points(i,j));
            if (x>1.e30 || (x!=0. && x<1.e-20))
                throw std::invalid_argument("Rescale nonzero point coordinates into [1e-20,1e30] magnitude");
        }
    }
}

class Metric_index {
    const int dimensions_;
    const Eigen::Index count_;
    Tree tree_;

    P point(Rows matrix,Eigen::Index row) const
    {
        const double* start=matrix.data()+matrix.outerStride()*row;
        return P(dimensions_,start,start+dimensions_);
    }

    template<class Native,class Query,class Convert>
    Output search(Eigen::Index count,int requested,bool farthest,
                  const Native& native,Query query_at,Convert convert) const
    {
        if (requested<0) throw std::invalid_argument("Expected k to be nonnegative");
        const auto k=(std::min)(count_,static_cast<Eigen::Index>(requested));
        if (count*k>2000000) throw std::invalid_argument("Nearest query output exceeds 2000000 matches");
        compas::RowMatrixXi index(count,k);
        Matrix distances(count,k);
        if (!k) return {std::move(index),std::move(distances)};

        using Metric=Adapted<Native>;
        using Search=CGAL::Incremental_neighbor_search<Search_traits,Metric,Splitter,Tree>;
        const Metric metric(Map{},native);
        // General rectangle bounds are recomputed by CGAL. They support
        // query objects and arbitrary positive order without borrowing
        // the orthogonal update formula used by the default 3D API.
        for (Eigen::Index row=0;row<count;++row) {
            const Search search(tree_,query_at(row),0.,!farthest,metric);
            auto it=search.begin(),end=search.end();
            std::vector<std::pair<double,int>> hits;
            hits.reserve(k);
            for (;it!=end;++it) {
                const auto& entry=*it;
                const double distance=entry.second;
                if (!(distance>=0.) || !std::isfinite(distance) || entry.first.second<0 || entry.first.second>=count_)
                    throw std::runtime_error("Invalid CGAL metric search candidate");
                if (hits.size()>=static_cast<std::size_t>(k) && distance!=hits.back().first) break;
                hits.emplace_back(distance,entry.first.second);
            }
            if (hits.size()<static_cast<std::size_t>(k))
                throw std::runtime_error("CGAL metric search produced too few neighbors");
            std::partial_sort(hits.begin(),hits.begin()+k,hits.end(),[farthest](const auto& a,const auto& b) {
                if (a.first==b.first) return a.second<b.second;
                return farthest?a.first>b.first:a.first<b.first;
            });
            for (Eigen::Index i=0;i<k;++i) {
                index(row,i)=hits[i].second;
                distances(row,i)=convert(hits[i].first);
            }
        }
        return {std::move(index),std::move(distances)};
    }

public:
    explicit Metric_index(Rows points)
        : dimensions_(static_cast<int>(points.cols())),count_(points.rows())
    {
        if (points.cols()<1 || points.cols()>32)
            throw std::invalid_argument("Expected input points of dimension 1..32");
        check_points(points,dimensions_,100000);
        std::vector<Entry> entries;
        entries.reserve(count_);
        for (Eigen::Index i=0;i<count_;++i) entries.emplace_back(point(points,i),static_cast<int>(i));
        if (!entries.empty()) {
            tree_.insert(entries.begin(),entries.end());
            tree_.build();
        }
    }

    Output neighbors(Rows queries,int count,double order,const V& weights,bool farthest) const
    {
        check_points(queries,dimensions_,100000);
        if (!std::isfinite(order) || order<1. || order>8. || weights.size()!=dimensions_ ||
            !weights.allFinite() || (weights.array()<1.e-10).any() || (weights.array()>1.e10).any())
            throw std::invalid_argument("Expected order 1..8 and one positive weight of magnitude 1e-10..1e10 per dimension");
        const Weighted distance(order,dimensions_,weights.data(),weights.data()+weights.size());
        return search(queries.rows(),count,farthest,distance,
                      [&](Eigen::Index i) {return point(queries,i);},
                      [&](double raw){return distance.inverse_of_transformed_distance(raw);});
    }

    Output box_neighbors(Rows lower,Rows upper,int count,bool farthest) const
    {
        check_points(lower,dimensions_,100000);
        check_points(upper,dimensions_,100000);
        if (lower.rows()!=upper.rows() || (lower.array()>upper.array()).any())
            throw std::invalid_argument("Expected matching ordered box bounds");
        return search(lower.rows(),count,farthest,Manhattan_box{},
                      [&](Eigen::Index i) {return Box_traits::Iso_box_d{point(lower,i),point(upper,i)};},
                      [](double raw){return raw;});
    }

    Output sphere_neighbors(Rows centers,const V& radii,int count,bool farthest) const
    {
        check_points(centers,dimensions_,100000);
        if (radii.size()!=centers.rows() || !radii.allFinite() ||
            (radii.array()<0.).any() || (radii.array()>1.e30).any() ||
            ((radii.array()>0.) && (radii.array()<1.e-20)).any())
            throw std::invalid_argument("Expected zero or positive radius of magnitude 1e-20..1e30 per query");
        return search(centers.rows(),count,farthest,Sphere_score{},
                      [&](Eigen::Index i){return Ball_traits::Sphere_d{point(centers,i),radii(i)*radii(i)};},
                      [](double raw){return raw;});
    }
};
}

NB_MODULE(_metric_point_search,m)
{
    nb::class_<Metric_index>(m,"MetricIndex")
        .def(nb::init<Rows>(),"points"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("neighbors",&Metric_index::neighbors,"queries"_a,"k"_a,"order"_a,"weights"_a,"farthest"_a,
             nb::call_guard<nb::gil_scoped_release>())
        .def("box_neighbors",&Metric_index::box_neighbors,"lower"_a,"upper"_a,"k"_a,"farthest"_a,
             nb::call_guard<nb::gil_scoped_release>())
        .def("sphere_neighbors",&Metric_index::sphere_neighbors,"centers"_a,"radii"_a,"k"_a,"farthest"_a,
             nb::call_guard<nb::gil_scoped_release>());
}
