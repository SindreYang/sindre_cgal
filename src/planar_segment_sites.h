// 欧氏及 L∞ 线段 Delaunay 图：原始站点映射保留共享端点与重复记录。
#pragma once

#include "compas.h"
#include "segment_voronoi_linf_2.h"
#include "voronoi_topology_2.h"
#include <CGAL/Segment_Delaunay_graph_adaptation_traits_2.h>
#include <CGAL/Segment_Delaunay_graph_adaptation_policies_2.h>
#include <CGAL/Box_intersection_d/Box_with_info_d.h>
#include <CGAL/box_intersection_d.h>
#include <CGAL/intersections.h>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

namespace compas::segment_sites {
using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using XY = std::array<double, 2>;
using Key = std::array<XY, 2>;
using Box = CGAL::Box_intersection_d::Box_with_info_d<double, 2, const Key*>;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;

inline Key key(XY a, XY b)
{
    if (b < a) std::swap(a,b);
    return {a,b};
}

template<class P>
XY xy(const P& p) { return {p.x(),p.y()}; }

template<class Site>
Key key(const Site& site)
{
    if (site.is_point()) return {xy(site.point()),xy(site.point())};
    return key(xy(site.source()),xy(site.target()));
}

inline K::Point_2 point(XY p) { return {p[0],p[1]}; }
inline bool is_point(const Key& a) { return a[0]==a[1]; }

inline void reject_intersection(const Key& a, const Key& b)
{
    if (is_point(a) && is_point(b)) return;
    const auto interior = [](XY p, const Key& s) {
        return p!=s[0] && p!=s[1] && K::Segment_2(point(s[0]),point(s[1])).has_on(point(p));
    };
    if (is_point(a) || is_point(b)) {
        if (is_point(a) ? interior(a[0],b) : interior(b[0],a))
            throw std::invalid_argument("A point or segment endpoint lies inside another segment; split it first");
        return;
    }
    const bool shared=a[0]==b[0] || a[0]==b[1] || a[1]==b[0] || a[1]==b[1];
    if (shared) {
        if (interior(a[0],b) || interior(a[1],b) || interior(b[0],a) || interior(b[1],a))
            throw std::invalid_argument("Collinear segments overlap; split or merge them first");
        return;
    }
    if (CGAL::do_intersect(K::Segment_2(point(a[0]),point(a[1])),
                           K::Segment_2(point(b[0]),point(b[1]))))
        throw std::invalid_argument("Segments intersect away from shared endpoints; split them first");
}

template<class Graph,bool Linf=false>
class SegmentSiteGraph {
public:
    static constexpr bool linf=Linf;
private:
    using Site = typename Graph::Site_2;
    using Point = typename Graph::Point_2;
    struct Record { int id=-1; std::vector<int> origins; };
    std::map<Key,Record> sites_;
    Graph graph_;

    int site_id(const Site& site) const { return sites_.at(key(site)).id; }

    static void validate(Rows data, int cols)
    {
        if (data.cols()!=cols || !data.allFinite()
            || data.rows()>(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite coordinate rows with int32 indices");
    }

public:
    SegmentSiteGraph(Rows points, Rows segments)
    {
        validate(points,2);
        validate(segments,4);
        if (segments.rows()>((std::numeric_limits<int>::max)()-points.rows())/3)
            throw std::invalid_argument("Too many site-source references for int32 offsets");
        for (Eigen::Index i=0;i<points.rows();++i) {
            XY p{points(i,0),points(i,1)};
            sites_[{p,p}].origins.push_back(static_cast<int>(i));
        }
        for (Eigen::Index i=0;i<segments.rows();++i) {
            const XY a{segments(i,0),segments(i,1)}, b{segments(i,2),segments(i,3)};
            if (a==b) throw std::invalid_argument("Zero-length segment; use a point site");
            const int source=static_cast<int>(points.rows()+i);
            sites_[key(a,b)].origins.push_back(source);
            sites_[{a,a}].origins.push_back(source);
            sites_[{b,b}].origins.push_back(source);
        }
        if (sites_.empty()) return;

        // 采用盒相交筛选候选，再按精确谓词区分合法共端、穿越、内点和重叠。
        std::vector<Box> boxes;
        boxes.reserve(sites_.size());
        for (const auto& item: sites_) {
            const auto& s=item.first;
            boxes.emplace_back(point(s[0]).bbox()+point(s[1]).bbox(), &s);
        }
        CGAL::box_self_intersection_d(boxes.begin(),boxes.end(),[](const Box& a,const Box& b) {
            reject_intersection(*a.info(),*b.info());
        });

        int id=0;
        for (auto& [s,record]: sites_) {
            record.id=id++;
            if (is_point(s))
                graph_.insert(Site::construct_site_2(Point(s[0][0],s[0][1])));
        }
        for (const auto& [s,record]: sites_)
            if (!is_point(s))
                graph_.insert(Site::construct_site_2(Point(s[0][0],s[0][1]),Point(s[1][0],s[1][1])));
        if (graph_.number_of_vertices()!=sites_.size())
            throw std::runtime_error("CGAL did not preserve the validated point and segment sites");
        for (auto it=graph_.finite_vertices_begin();it!=graph_.finite_vertices_end();++it)
            (void)site_id(it->site());
    }

    auto sites() const
    {
        compas::RowMatrixXd geometry(sites_.size(),4);
        Eigen::VectorXi offsets(sites_.size()+1);
        std::vector<int> refs;
        offsets[0]=0;
        for (const auto& [s,r]: sites_) {
            geometry.row(r.id) << s[0][0],s[0][1],s[1][0],s[1][1];
            refs.insert(refs.end(),r.origins.begin(),r.origins.end());
            offsets[r.id+1]=static_cast<int>(refs.size());
        }
        Eigen::VectorXi sources(refs.size());
        std::copy(refs.begin(),refs.end(),sources.data());
        return std::make_tuple(std::move(geometry),std::move(offsets),std::move(sources));
    }

    auto edges() const
    {
        std::set<std::pair<int,int>> unique;
        for (auto it=graph_.finite_edges_begin();it!=graph_.finite_edges_end();++it) {
            const auto& [f,i]=*it;
            const int a=site_id(f->vertex((i+1)%3)->site());
            const int b=site_id(f->vertex((i+2)%3)->site());
            if (a!=b) unique.emplace(std::min(a,b),std::max(a,b));
        }
        compas::RowMatrixXi result(unique.size(),2);
        Eigen::Index i=0;
        for (auto [a,b]: unique) result.row(i++) << a,b;
        return result;
    }

    bool is_valid() const { return graph_.is_valid(false,1); }

    auto voronoi_topology() const requires (!Linf)
    {
        using AT=CGAL::Segment_Delaunay_graph_adaptation_traits_2<Graph>;
        using AP=CGAL::Segment_Delaunay_graph_caching_degeneracy_removal_policy_2<Graph>;
        return ::voronoi_topology::adapt<AT,AP>(graph_,[this](const auto& v) { return site_id(v->site()); });
    }

    auto voronoi() const requires Linf
    {
        return segment_linf::geometry(graph_,[this](const auto& site) { return site_id(site); });
    }

    Eigen::VectorXi nearest(Rows queries) const
    {
        validate(queries,2);
        Eigen::VectorXi result(queries.rows());
        if (sites_.empty()) {
            result.setConstant(-1);
            return result;
        }
        typename Graph::Vertex_handle start;
        for (Eigen::Index i=0;i<queries.rows();++i) {
            start=graph_.nearest_neighbor(Point(queries(i,0),queries(i,1)),start);
            result[i]=site_id(start->site());
        }
        return result;
    }
};

template<class Impl>
void bind(nb::module_& m)
{
    auto cls=nb::class_<Impl>(m,"SegmentDelaunayGraph2");
    cls
        .def(nb::init<Rows,Rows>(),"points"_a,"segments"_a)
        .def("get_sites",&Impl::sites)
        .def("get_edges",&Impl::edges)
        .def("get_nearest",&Impl::nearest,"queries"_a)
        .def("is_valid",&Impl::is_valid);
    if constexpr (Impl::linf) cls.def("get_voronoi",&Impl::voronoi);
    else cls.def("get_voronoi_topology",&Impl::voronoi_topology);
}
} // namespace compas::segment_sites
