// CGAL 本身负责创建并拆分相交站点。来源匹配只验证精确包含，不生成新站点。
#pragma once
#include "compas.h"
#include "segment_voronoi_linf_2.h"
#include <CGAL/Box_intersection_d/Box_with_info_d.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/box_intersection_d.h>
#include <CGAL/intersections.h>
#include <array>
#include <map>
#include <set>
#include <variant>

namespace segment_intersections {
using Kernel=CGAL::Simple_cartesian<CGAL::Exact_rational>;
using P=Kernel::Point_2;
using Key=std::pair<P,P>;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using Box=CGAL::Box_intersection_d::Box_with_info_d<double,2,int>;

inline Key edge(P a,P b)
{
    if (b<a) std::swap(a,b);
    return {std::move(a),std::move(b)};
}

inline std::vector<Box> boxes(const std::vector<Key>& keys)
{
    std::vector<Box> result;
    result.reserve(keys.size());
    for (std::size_t i=0;i<keys.size();++i)
        result.emplace_back(keys[i].first.bbox()+keys[i].second.bbox(),static_cast<int>(i));
    return result;
}

template<class Graph,bool Linf>
class IntersectionGraph {
    using Site=typename Graph::Site_2;
    Graph graph_;
    std::map<Key,int> ids_;
    std::vector<Key> keys_;
    std::vector<std::vector<int>> origins_;

    static void validate(Rows rows,int cols)
    {
        if (rows.cols()!=cols || !rows.allFinite() || rows.rows()>=(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite segment site coordinates with int32 indices");
    }

    static Key geometry_of(const Site& site)
    {
        if (site.is_point()) return Key{site.point(),site.point()};
        return edge(site.source(),site.target());
    }

    int id(const Site& site) const { return ids_.at(geometry_of(site)); }

public:
    IntersectionGraph(Rows points,Rows segments)
    {
        validate(points,2);
        validate(segments,4);
        if (segments.rows()>=(std::numeric_limits<int>::max)()-points.rows())
            throw std::invalid_argument("Too many original segment sources");
        std::vector<Key> inputs,unique_lines;
        std::set<P> vertices;
        std::set<Key> lines;
        for (Eigen::Index i=0;i<points.rows();++i) {
            P p(points(i,0),points(i,1));
            inputs.emplace_back(p,p);
            vertices.insert(p);
        }
        for (Eigen::Index i=0;i<segments.rows();++i) {
            const P a(segments(i,0),segments(i,1)), b(segments(i,2),segments(i,3));
            if (a==b) throw std::invalid_argument("Zero-length segment; use a point site");
            const auto item=edge(a,b);
            inputs.push_back(item);
            if (lines.insert(item).second) unique_lines.push_back(item);
            vertices.insert(a); vertices.insert(b);
        }
        if (inputs.empty()) return;
        auto overlap_boxes=boxes(unique_lines);
        CGAL::box_self_intersection_d(overlap_boxes.begin(),overlap_boxes.end(),[&](const Box& p,const Box& q) {
            const auto& a=unique_lines[p.info()];
            const auto& b=unique_lines[q.info()];
            if (!CGAL::collinear(a.first,a.second,b.first) || !CGAL::collinear(a.first,a.second,b.second)) return;
            const auto hit=CGAL::intersection(Kernel::Segment_2(a.first,a.second),Kernel::Segment_2(b.first,b.second));
            if (hit && std::get_if<Kernel::Segment_2>(&*hit))
                throw std::invalid_argument("Positive-length collinear overlap must be split before inserting");
        });

        for (const auto& p:vertices) graph_.insert(Site::construct_site_2(p));
        for (const auto& [a,b]:lines) graph_.insert(Site::construct_site_2(a,b));
        for (auto it=graph_.finite_vertices_begin();it!=graph_.finite_vertices_end();++it)
            ids_.emplace(geometry_of(it->site()),-1);
        if (ids_.size()!=graph_.number_of_vertices() || ids_.size()>=(std::numeric_limits<int>::max)())
            throw std::runtime_error("Distinct native split sites must have unique geometric keys");

        keys_.reserve(ids_.size());
        for (auto& [item,index]:ids_) {
            index=static_cast<int>(keys_.size());
            keys_.push_back(item);
        }
        origins_.resize(keys_.size());
        auto original_boxes=boxes(inputs),split_boxes=boxes(keys_);
        CGAL::box_intersection_d(split_boxes.begin(),split_boxes.end(),original_boxes.begin(),original_boxes.end(),
            [&](const Box& output,const Box& original) {
                const auto& got=keys_[output.info()];
                const auto& source=inputs[original.info()];
                const bool contains= source.first==source.second ? got==source :
                    Kernel::Segment_2(source.first,source.second).has_on(got.first) &&
                    Kernel::Segment_2(source.first,source.second).has_on(got.second);
                if (contains) origins_[output.info()].push_back(original.info());
            });
        for (auto& refs:origins_) {
            if (refs.empty()) throw std::runtime_error("A native split site has no verified original source");
            std::sort(refs.begin(),refs.end());
        }
    }

    bool is_valid() const { return graph_.is_valid(false,1); }

    auto sites() const
    {
        compas::RowMatrixXd geometry(keys_.size(),4);
        Eigen::VectorXi offsets(keys_.size()+1);
        std::vector<int> references;
        std::map<std::pair<double,double>,P> seen;
        const auto round=[&](const P& p) {
            const auto value=std::make_pair(CGAL::to_double(p.x()),CGAL::to_double(p.y()));
            if (!std::isfinite(value.first) || !std::isfinite(value.second))
                throw std::overflow_error("Native split site exceeds float64 coordinates");
            const auto [it,inserted]=seen.emplace(value,p);
            if (!inserted && it->second!=p)
                throw std::overflow_error("Two distinct exact split points collapse at float64 precision");
            return value;
        };
        offsets(0)=0;
        for (std::size_t i=0;i<keys_.size();++i) {
            const auto [x,y]=round(keys_[i].first);
            const auto [a,b]=round(keys_[i].second);
            geometry.row(i)<<x,y,a,b;
            if (references.size()+origins_[i].size()>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
                throw std::overflow_error("Too many original segment sources in native split output");
            references.insert(references.end(),origins_[i].begin(),origins_[i].end());
            offsets(i+1)=static_cast<int>(references.size());
        }
        Eigen::VectorXi source(references.size());
        std::copy(references.begin(),references.end(),source.data());
        return std::make_tuple(std::move(geometry),std::move(offsets),std::move(source));
    }

    compas::RowMatrixXi edges() const
    {
        std::set<std::pair<int,int>> pairs;
        for (auto it=graph_.finite_edges_begin();it!=graph_.finite_edges_end();++it) {
            const auto& [f,i]=*it;
            const auto a=id(f->vertex(graph_.cw(i))->site()),b=id(f->vertex(graph_.ccw(i))->site());
            if (a!=b) pairs.emplace((std::min)(a,b),(std::max)(a,b));
        }
        compas::RowMatrixXi out(pairs.size(),2);
        Eigen::Index i=0;
        for (const auto [a,b]:pairs) out.row(i++)<<a,b;
        return out;
    }

    Eigen::VectorXi nearest(Rows rows) const
    {
        validate(rows,2);
        Eigen::VectorXi result=Eigen::VectorXi::Constant(rows.rows(),-1);
        typename Graph::Vertex_handle hint;
        for (Eigen::Index i=0;i<rows.rows() && !keys_.empty();++i) {
            hint=graph_.nearest_neighbor(P(rows(i,0),rows(i,1)),hint);
            result(i)=id(hint->site());
        }
        return result;
    }

    auto voronoi() const requires Linf
    {
        return segment_linf::geometry(graph_,[this](const auto& site) { return id(site); });
    }
};

template<class Graph,bool Linf>
void bind(nb::module_& module)
{
    using State=IntersectionGraph<Graph,Linf>;
    auto cls=nb::class_<State>(module,"SegmentDelaunayGraph2");
    cls.def(nb::init<Rows,Rows>())
       .def("get_sites",&State::sites)
       .def("get_edges",&State::edges)
       .def("get_nearest",&State::nearest)
       .def("is_valid",&State::is_valid);
    if constexpr (Linf) cls.def("get_voronoi",&State::voronoi);
}
} // namespace segment_intersections
