// 精确可编辑排列。保留原生曲线历史、开放边界及叠加的双侧 DCEL 来源。
#include "planar_segments.h"
#include <CGAL/Arr_default_overlay_traits.h>
#include <CGAL/Arr_linear_traits_2.h>
#include <CGAL/Arr_walk_along_line_point_location.h>
#include <CGAL/Arrangement_with_history_2.h>
#include <nanobind/stl/shared_ptr.h>
#include <algorithm>
#include <array>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <tuple>
#include <variant>
#include <vector>

namespace {
using K=planar::Kernel;
using Point=K::Point_2;
using Traits=CGAL::Arr_linear_traits_2<K>;
using Arr=CGAL::Arrangement_with_history_2<Traits>;
using Curve=Traits::Curve_2;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using Vtx=Arr::Vertex_const_handle;
using Edge=Arr::Halfedge_const_handle;
using Face=Arr::Face_const_handle;
using IdMap=std::map<const void*,int>;
using OriginRow=std::array<int,4>;
constexpr int limit=(std::numeric_limits<int>::max)();

template<class Handle>
const void* key(const Handle& h) { return std::addressof(*h); }

template<class Handle>
int id(const IdMap& ids,const Handle& h)
{
    const auto at=ids.find(key(h));
    return at==ids.end() ? -1 : at->second;
}

struct Index {
    std::vector<Vtx> vertices;
    std::vector<Edge> edges;
    std::vector<Face> faces;
    IdMap vid,hid,fid;

    explicit Index(const Arr& a)
    {
        if (a.number_of_vertices()>limit || a.number_of_halfedges()>limit ||
            a.number_of_faces()>limit)
            throw std::overflow_error("Arrangement topology exceeds int32 indices");
        for (auto v=a.vertices_begin();v!=a.vertices_end();++v) {
            if (v->is_at_open_boundary()) continue;
            vid.emplace(key(v),static_cast<int>(vertices.size()));
            vertices.emplace_back(v);
        }
        for (auto e=a.edges_begin();e!=a.edges_end();++e) {
            const Edge h=e;
            if (h->is_fictitious()) continue;
            hid.emplace(key(h),static_cast<int>(2*edges.size()));
            hid.emplace(key(h->twin()),static_cast<int>(2*edges.size()+1));
            edges.push_back(h);
        }
        for (auto f=a.faces_begin();f!=a.faces_end();++f) {
            fid.emplace(key(f),static_cast<int>(faces.size()));
            faces.emplace_back(f);
        }
    }

    std::array<int,2> source(Vtx h) const { return {{0,id(vid,h)}}; }
    std::array<int,2> source(Edge h) const
    {
        const int i=id(hid,h);
        return {{1,i<0 ? -1 : i/2}};
    }
    std::array<int,2> source(Face h) const { return {{2,id(fid,h)}}; }
};

class OverlayTraits : public CGAL::Arr_default_overlay_traits<Arr> {
    const Index& left_;
    const Index& right_;
    using V=Arr::Vertex_handle;
    using E=Arr::Halfedge_handle;
    using F=Arr::Face_handle;
    template<class A,class B>
    OriginRow row(A a,B b) const
    {
        const auto left=left_.source(a),right=right_.source(b);
        return {{left[0],left[1],right[0],right[1]}};
    }
public:
    using Origins=std::map<const void*,OriginRow>;
    mutable Origins vertices,edges,faces;

    OverlayTraits(const Index& a,const Index& b) : left_(a),right_(b) {}
    void create_vertex(Vtx a,Vtx b,V o) const override { vertices[key(o)]=row(a,b); }
    void create_vertex(Vtx a,Edge b,V o) const override { vertices[key(o)]=row(a,b); }
    void create_vertex(Vtx a,Face b,V o) const override { vertices[key(o)]=row(a,b); }
    void create_vertex(Edge a,Vtx b,V o) const override { vertices[key(o)]=row(a,b); }
    void create_vertex(Face a,Vtx b,V o) const override { vertices[key(o)]=row(a,b); }
    void create_vertex(Edge a,Edge b,V o) const override { vertices[key(o)]=row(a,b); }
    void create_edge(Edge a,Edge b,E o) const override
    {
        edges[key(o)]=edges[key(o->twin())]=row(a,b);
    }
    void create_edge(Edge a,Face b,E o) const override
    {
        edges[key(o)]=edges[key(o->twin())]=row(a,b);
    }
    void create_edge(Face a,Edge b,E o) const override
    {
        edges[key(o)]=edges[key(o->twin())]=row(a,b);
    }
    void create_face(Face a,Face b,F o) const override { faces[key(o)]=row(a,b); }

    template<class Handles>
    static compas::RowMatrixXi snapshot(const Origins& origin,const Handles& handles)
    {
        compas::RowMatrixXi output(handles.size(),4);
        for (std::size_t i=0;i<handles.size();++i) {
            const auto at=origin.find(key(handles[i]));
            if (at==origin.end())
                throw std::runtime_error("CGAL overlay did not report both origins");
            for (int j=0;j<4;++j) output(i,j)=at->second[j];
        }
        return output;
    }
};

struct ComparePoint {
    bool operator()(const Point& a,const Point& b) const
    { return CGAL::compare_xy(a,b)==CGAL::SMALLER; }
};

auto csr(std::vector<std::vector<int>>& lists)
{
    Eigen::VectorXi offsets(lists.size()+1);
    offsets[0]=0;
    std::vector<int> flat;
    for (std::size_t i=0;i<lists.size();++i) {
        auto& list=lists[i];
        std::sort(list.begin(),list.end());
        if (list.size()>static_cast<std::size_t>(limit)-flat.size())
            throw std::overflow_error("Arrangement history exceeds int32 offsets");
        flat.insert(flat.end(),list.begin(),list.end());
        offsets[i+1]=static_cast<int>(flat.size());
    }
    Eigen::VectorXi values(flat.size());
    std::copy(flat.begin(),flat.end(),values.data());
    return std::make_tuple(std::move(offsets),std::move(values));
}

std::array<double,5> primitive(const Curve& curve,planar::RoundedVertices& rounded)
{
    if (curve.is_segment()) {
        const auto s=curve.segment();
        const auto a=rounded(s.source()),b=rounded(s.target());
        return {{0,a.first,a.second,b.first,b.second}};
    }
    const bool ray=curve.is_ray();
    const auto p=ray ? curve.ray().source() : curve.line().point(0);
    const auto v=ray ? curve.ray().to_vector() : curve.line().to_vector();
    const auto xy=rounded(p);
    // 限定方向分量范围避免原系数溢出；几何不是用这个显示向量重建的。
    const auto scale=(std::max)(CGAL::abs(v.x()),CGAL::abs(v.y()));
    return {{ray ? 1.0 : 2.0,xy.first,xy.second,CGAL::to_double(v.x()/scale),CGAL::to_double(v.y()/scale)}};
}

class ArrangementHistory2 {
    Arr arr_;
    std::set<Point,ComparePoint> points_;
    std::map<const Curve*,int> ids_;
    std::map<int,Arr::Curve_handle> curves_;
    int next_=0;

    int register_curve(Arr::Curve_handle h)
    {
        const int index=next_++;
        curves_.emplace(index,h);
        ids_.emplace(static_cast<const Curve*>(std::addressof(*h)),index);
        return index;
    }

    void compact_edges()
    {
        // 仅合并度数为 2、未显式插入且历史集合兼容的公共端点。
        for (auto v=arr_.vertices_begin();v!=arr_.vertices_end();) {
            const Arr::Vertex_handle candidate=v++;
            if (candidate->is_at_open_boundary() || candidate->degree()!=2 ||
                points_.contains(candidate->point()))
                continue;
            auto h=candidate->incident_halfedges();
            const Arr::Halfedge_handle a=h;
            const Arr::Halfedge_handle b=++h;
            if (a==b || a==b->twin() || a->is_fictitious() || b->is_fictitious()) continue;
            if (arr_.are_mergeable(a,b)) arr_.merge_edge(a,b);
        }
    }

public:
    Eigen::VectorXi insert_curves(Rows rows)
    {
        if (rows.cols()!=5 || !rows.allFinite() || rows.rows()>limit-next_)
            throw std::invalid_argument("Expected finite Nx5 planar linear primitives within int32 curve indices");
        std::vector<Curve> pending;
        pending.reserve(rows.rows());
        for (Eigen::Index i=0;i<rows.rows();++i) {
            const Point p(rows(i,1),rows(i,2)),q(rows(i,3),rows(i,4));
            if (p==q) throw std::invalid_argument("A linear primitive needs two distinct points");
            const double kind=rows(i,0);
            if (kind==0) pending.emplace_back(K::Segment_2(p,q));
            else if (kind==1) pending.emplace_back(K::Ray_2(p,q));
            else if (kind==2) pending.emplace_back(K::Line_2(p,q));
            else throw std::invalid_argument("Primitive kind must be 0 (segment), 1 (ray) or 2 (line)");
        }
        Eigen::VectorXi ids(rows.rows());
        for (Eigen::Index i=0;i<rows.rows();++i)
            ids[i]=register_curve(CGAL::insert(arr_,pending[i]));
        return ids;
    }

    void insert_points(Rows rows)
    {
        if (rows.cols()!=2 || !rows.allFinite())
            throw std::invalid_argument("Expected finite Nx2 points");
        for (Eigen::Index i=0;i<rows.rows();++i) {
            const Point p(rows(i,0),rows(i,1));
            if (points_.insert(p).second)
                CGAL::insert_point(static_cast<Arr::Base_arrangement_2&>(arr_),p);
        }
    }

    std::size_t remove_curve(int index)
    {
        const auto it=curves_.find(index);
        if (it==curves_.end()) throw std::invalid_argument("Unknown arrangement curve ID");
        const auto h=it->second;
        ids_.erase(static_cast<const Curve*>(std::addressof(*h)));
        curves_.erase(it);
        const std::size_t removed=CGAL::remove_curve(arr_,h);
        for (const Point& p:points_)
            CGAL::insert_point(static_cast<Arr::Base_arrangement_2&>(arr_),p);
        compact_edges();
        return removed;
    }

    auto geometry() const
    {
        const Index index(arr_);
        planar::RoundedVertices rounded;
        compas::RowMatrixXd V(index.vertices.size(),2),E(index.edges.size(),5);
        compas::RowMatrixXi H(2*index.edges.size(),6);
        Eigen::VectorXi unbounded(index.faces.size());
        for (std::size_t i=0;i<index.vertices.size();++i) {
            const auto xy=rounded(index.vertices[i]->point());
            V.row(i)<<xy.first,xy.second;
        }
        auto write=[&](const Edge& h,std::size_t i) {
            H.row(i)<<id(index.vid,h->source()),id(index.vid,h->target()),id(index.hid,h->twin()),
                id(index.hid,h->next()),id(index.hid,h->prev()),id(index.fid,h->face());
        };
        for (std::size_t i=0;i<index.edges.size();++i) {
            const auto h=index.edges[i];
            const auto edge=primitive(h->curve(),rounded);
            for (int j=0;j<5;++j) E(i,j)=edge[j];
            write(h,2*i);
            write(h->twin(),2*i+1);
        }
        for (std::size_t i=0;i<index.faces.size();++i) unbounded[i]=index.faces[i]->is_unbounded();
        return std::make_tuple(std::move(V),std::move(E),std::move(H),std::move(unbounded));
    }

    auto history() const
    {
        const Index index(arr_);
        std::vector<std::vector<int>> origins(index.edges.size()), induced(curves_.size());
        for (std::size_t i=0;i<index.edges.size();++i) {
            const auto h=index.edges[i];
            for (auto c=arr_.originating_curves_begin(h);c!=arr_.originating_curves_end(h);++c)
                origins[i].push_back(ids_.at(std::addressof(*c)));
        }
        planar::RoundedVertices rounded;
        Eigen::VectorXi curve_ids(curves_.size());
        compas::RowMatrixXd originals(curves_.size(),5);
        std::size_t i=0;
        for (const auto& [index_id,handle]:curves_) {
            curve_ids[i]=index_id;
            const auto original=primitive(*handle,rounded);
            for (int j=0;j<5;++j) originals(i,j)=original[j];
            for (auto e=arr_.induced_edges_begin(handle);e!=arr_.induced_edges_end(handle);++e) {
                const int edge_id=id(index.hid,*e);
                if (edge_id<0) throw std::runtime_error("CGAL returned an invalid history edge");
                induced[i].push_back(edge_id/2);
            }
            ++i;
        }
        auto [oo,oi]=csr(origins);
        auto [io,ii]=csr(induced);
        return std::make_tuple(std::move(curve_ids),std::move(originals),std::move(oo),std::move(oi),
                               std::move(io),std::move(ii));
    }

    auto locate(Rows xy) const
    {
        if (xy.cols()!=2 || !xy.allFinite())
            throw std::invalid_argument("Expected finite Nx2 query coordinates");
        const Index index(arr_);
        CGAL::Arr_walk_along_line_point_location<Arr::Base_arrangement_2> locate(arr_);
        compas::RowMatrixXi result(xy.rows(),2);
        for (Eigen::Index i=0;i<xy.rows();++i) {
            const auto found=locate.locate(Point(xy(i,0),xy(i,1)));
            const auto [kind,index_id]=std::visit([&](auto h){ return index.source(h); },found);
            if (index_id<0) throw std::runtime_error("CGAL returned a nonfinite location");
            result.row(i)<<kind,index_id;
        }
        return result;
    }

    auto overlay(const ArrangementHistory2& right) const
    {
        if (curves_.size()+right.curves_.size()>limit)
            throw std::overflow_error("Arrangement history exceeds int32 indices");
        auto output=std::make_shared<ArrangementHistory2>();
        // CGAL 的原曲线指针映射要求叠加的两侧具有独立存储。
        const auto copied=this==&right ? std::make_unique<Arr>(right.arr_) : nullptr;
        const Arr& b=copied ? *copied : right.arr_;
        const Index ai(arr_),bi(b);
        OverlayTraits traits(ai,bi);
        CGAL::overlay(arr_,b,output->arr_,traits);
        output->points_=points_;
        output->points_.insert(right.points_.begin(),right.points_.end());
        compas::RowMatrixXi curve_origins(curves_.size()+right.curves_.size(),3);
        auto out=output->arr_.curves_begin();
        auto read=[&](const ArrangementHistory2& source,int side) {
            for (auto c=source.arr_.curves_begin();c!=source.arr_.curves_end();++c,++out) {
                if (out==output->arr_.curves_end())
                    throw std::runtime_error("CGAL overlay did not preserve its original curves");
                const int result_id=output->register_curve(out);
                const int source_id=source.ids_.at(static_cast<const Curve*>(std::addressof(*c)));
                curve_origins.row(result_id)<<result_id,side,source_id;
            }
        };
        read(*this,0);
        read(right,1);
        if (out!=output->arr_.curves_end())
            throw std::runtime_error("Unexpected original curves in CGAL overlay");
        const Index out_index(output->arr_);
        return std::make_tuple(std::move(output),std::move(curve_origins),
            OverlayTraits::snapshot(traits.vertices,out_index.vertices),
            OverlayTraits::snapshot(traits.edges,out_index.edges),
            OverlayTraits::snapshot(traits.faces,out_index.faces));
    }

    bool is_valid() const { return arr_.is_valid(); }
};
}

NB_MODULE(_arrangement_history_2,m)
{
    nb::class_<ArrangementHistory2>(m,"ArrangementHistory2")
        .def(nb::init<>())
        .def("insert_curves",&ArrangementHistory2::insert_curves,"curves"_a)
        .def("insert_points",&ArrangementHistory2::insert_points,"points"_a)
        .def("remove_curve",&ArrangementHistory2::remove_curve,"curve_id"_a)
        .def("get_geometry",&ArrangementHistory2::geometry)
        .def("get_history",&ArrangementHistory2::history)
        .def("locate",&ArrangementHistory2::locate,"xy"_a)
        .def("overlay",&ArrangementHistory2::overlay,"other"_a)
        .def("is_valid",&ArrangementHistory2::is_valid);
}
