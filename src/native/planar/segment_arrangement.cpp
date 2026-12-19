// 精确线段排列：CGAL DCEL 半边/边界环及原始线段来源。
#include "planar_segments.h"
#include <CGAL/Arr_consolidated_curve_data_traits_2.h>
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Arr_walk_along_line_point_location.h>
#include <CGAL/Arrangement_2.h>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <variant>
#include <vector>

namespace {
using Traits=CGAL::Arr_consolidated_curve_data_traits_2<CGAL::Arr_segment_traits_2<planar::Kernel>,int>;
using Arr=CGAL::Arrangement_2<Traits>;
using Point=planar::Point;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using Vtx=Arr::Vertex_const_handle;
using Halfedge=Arr::Halfedge_const_handle;
using Face=Arr::Face_const_handle;

template<class Handle>
const void* key(const Handle& handle) { return static_cast<const void*>(&*handle); }

template<class Rows>
auto csr(const Rows& lists)
{
    Eigen::VectorXi offsets(lists.size()+1);
    offsets[0]=0;
    std::vector<int> flat;
    for (std::size_t i=0;i<lists.size();++i) {
        if (lists[i].size()>static_cast<std::size_t>((std::numeric_limits<int>::max)())-flat.size())
            throw std::overflow_error("Arrangement references exceed int32 offsets");
        flat.insert(flat.end(),lists[i].begin(),lists[i].end());
        offsets[i+1]=static_cast<int>(flat.size());
    }
    Eigen::VectorXi ids(flat.size());
    std::copy(flat.begin(),flat.end(),ids.data());
    return std::make_tuple(std::move(offsets),std::move(ids));
}

class SegmentArrangement2 {
    Arr arr_;
    std::vector<Vtx> vertices_;
    std::vector<Halfedge> edges_;  // 每条无向边以较小端点为起点。
    std::vector<Face> faces_;
    std::vector<std::vector<int>> source_;
    std::map<const void*,int> vid_,hid_,fid_;

    int v_id(const Vtx& v) const { return vid_.at(key(v)); }
    int h_id(const Halfedge& e) const { return hid_.at(key(e)); }
    int f_id(const Face& f) const { return fid_.at(key(f)); }

    void index()
    {
        const auto cap=static_cast<std::size_t>((std::numeric_limits<int>::max)());
        if (arr_.number_of_vertices()>cap || arr_.number_of_halfedges()>cap || arr_.number_of_faces()>cap)
            throw std::overflow_error("Arrangement topology exceeds int32 indices");
        for (auto v=arr_.vertices_begin();v!=arr_.vertices_end();++v) vertices_.emplace_back(v);
        std::sort(vertices_.begin(),vertices_.end(),[](const Vtx& a,const Vtx& b) {
            return CGAL::compare_xy(a->point(),b->point())==CGAL::SMALLER;
        });
        for (std::size_t i=0;i<vertices_.size();++i) vid_.emplace(key(vertices_[i]),static_cast<int>(i));
        for (auto e=arr_.edges_begin();e!=arr_.edges_end();++e) {
            Halfedge h=e;
            if (v_id(h->source())>v_id(h->target())) h=h->twin();
            edges_.push_back(h);
        }
        auto endpoints=[&](const Halfedge& e){return std::make_pair(v_id(e->source()),v_id(e->target()));};
        std::sort(edges_.begin(),edges_.end(),[&](const Halfedge& a,const Halfedge& b) {
            return endpoints(a)<endpoints(b);
        });
        source_.reserve(edges_.size());
        for (std::size_t i=0;i<edges_.size();++i) {
            const auto e=edges_[i];
            hid_.emplace(key(e),static_cast<int>(2*i));
            hid_.emplace(key(e->twin()),static_cast<int>(2*i+1));
            const auto& data=e->curve().data();
            source_.emplace_back(data.begin(),data.end());
            std::sort(source_.back().begin(),source_.back().end());
        }
        faces_.push_back(arr_.unbounded_face());
        for (auto f=arr_.faces_begin();f!=arr_.faces_end();++f)
            if (!f->is_unbounded()) faces_.emplace_back(f);
        for (std::size_t i=0;i<faces_.size();++i) fid_.emplace(key(faces_[i]),static_cast<int>(i));
    }

public:
    explicit SegmentArrangement2(Rows rows)
    {
        if (rows.rows()>(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Too many input segments for int32 source indices");
        const auto segments=planar::read_segments(rows);
        std::vector<Traits::Curve_2> curves;
        curves.reserve(segments.size());
        for (std::size_t i=0;i<segments.size();++i)
            curves.emplace_back(segments[i],static_cast<int>(i));
        if (!curves.empty()) CGAL::insert(arr_,curves.begin(),curves.end());
        index();
    }

    auto geometry() const
    {
        planar::RoundedVertices rounded;
        compas::RowMatrixXd V(vertices_.size(),2);
        for (std::size_t i=0;i<vertices_.size();++i) {
            const auto [x,y]=rounded(vertices_[i]->point());
            V.row(i)<<x,y;
        }
        compas::RowMatrixXi H(2*edges_.size(),6);
        auto write=[&](const Halfedge& h,int i){
            H.row(i)<<v_id(h->source()),v_id(h->target()),h_id(h->twin()),
                      h_id(h->next()),h_id(h->prev()),f_id(h->face());
        };
        for (std::size_t i=0;i<edges_.size();++i) {
            write(edges_[i],static_cast<int>(2*i));
            write(edges_[i]->twin(),static_cast<int>(2*i+1));
        }
        std::vector<std::vector<int>> cycles;
        std::vector<std::array<int,2>> cycle_info;
        auto add_cycle=[&](auto first,int face,bool inner){
            auto h=first;
            std::vector<int> out;
            do { out.push_back(h_id(h)); } while (++h!=first);
            std::rotate(out.begin(),std::min_element(out.begin(),out.end()),out.end());
            cycles.push_back(std::move(out));
            cycle_info.push_back({face,inner ? 1 : 0});
        };
        for (std::size_t i=0;i<faces_.size();++i) {
            const auto f=faces_[i];
            for (auto c=f->outer_ccbs_begin();c!=f->outer_ccbs_end();++c) add_cycle(*c,static_cast<int>(i),false);
            for (auto c=f->inner_ccbs_begin();c!=f->inner_ccbs_end();++c) add_cycle(*c,static_cast<int>(i),true);
        }
        compas::RowMatrixXi CI(cycle_info.size(),2);
        for (std::size_t i=0;i<cycle_info.size();++i) CI.row(i)<<cycle_info[i][0],cycle_info[i][1];
        auto [co,ch]=csr(cycles);
        auto [so,si]=csr(source_);
        return std::make_tuple(std::move(V),std::move(H),static_cast<int>(faces_.size()),
                               std::move(CI),std::move(co),std::move(ch),std::move(so),std::move(si));
    }

    auto locate(Rows xy) const
    {
        if (xy.cols()!=2 || !xy.allFinite() || xy.rows()>(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite Nx2 query coordinates");
        CGAL::Arr_walk_along_line_point_location<Arr> pl(arr_);
        compas::RowMatrixXi DI(xy.rows(),2);
        std::vector<std::vector<int>> locations(xy.rows());
        for (Eigen::Index i=0;i<xy.rows();++i) {
            const auto result=pl.locate(Point(xy(i,0),xy(i,1)));
            if (const auto* f=std::get_if<Face>(&result)) {
                DI.row(i)<<2,f_id(*f);
            } else if (const auto* e=std::get_if<Halfedge>(&result)) {
                const int id=h_id(*e)/2;
                DI.row(i)<<1,id;
                locations[i]=source_.at(id);
            } else if (const auto* v=std::get_if<Vtx>(&result)) {
                DI.row(i)<<0,v_id(*v);
                // 输入无孤点；一个顶点的来源是所有入射子段来源的并集。
                auto h=(*v)->incident_halfedges();
                const auto start=h;
                std::set<int> distinct;
                do {
                    const auto& ids=source_.at(h_id(h)/2);
                    distinct.insert(ids.begin(),ids.end());
                } while (++h!=start);
                locations[i].assign(distinct.begin(),distinct.end());
            } else throw std::runtime_error("Could not locate query in CGAL arrangement");
        }
        auto [off,ids]=csr(locations);
        return std::make_tuple(std::move(DI),std::move(off),std::move(ids));
    }
};
}

NB_MODULE(_segment_arrangement,m)
{
    nb::class_<SegmentArrangement2>(m,"SegmentArrangement2")
        .def(nb::init<Rows>(),"segments"_a)
        .def("get_geometry",&SegmentArrangement2::geometry)
        .def("locate",&SegmentArrangement2::locate,"xy"_a);
}
