// CGAL 圆弧/线段排列；保留有向曲线原语、半边相邻及源曲线。
#include "planar_segments.h"
#include <CGAL/Arr_circle_segment_traits_2.h>
#include <CGAL/Arr_consolidated_curve_data_traits_2.h>
#include <CGAL/Arr_walk_along_line_point_location.h>
#include <CGAL/Arrangement_2.h>
#include <CGAL/Root_of_traits.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <variant>
#include <vector>

namespace {
using K=planar::Kernel;
using FT=K::FT;
using Base=CGAL::Arr_circle_segment_traits_2<K>;
using Traits=CGAL::Arr_consolidated_curve_data_traits_2<Base,int>;
using Arr=CGAL::Arrangement_2<Traits>;
using Point=Traits::Point_2;
using Vtx=Arr::Vertex_const_handle;
using Edge=Arr::Halfedge_const_handle;
using Face=Arr::Face_const_handle;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;

template<class Handle>
const void* key(const Handle& handle) { return static_cast<const void*>(&*handle); }

template<class Exact>
double round_exact(const Exact& x)
{
    // 圆根近似可能中间上溢或消去；校对精确相邻值，不可靠时有界二进制搜索。
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(std::uint64_t));
    const bool negative=x<FT(0);
    const Exact u=negative ? -x : x;
    const double cap=(std::numeric_limits<double>::max)();
    if (u>FT(cap)) throw std::overflow_error("Exact circular arrangement coordinate exceeds float64");
    double lo=0.,hi=cap;
    const double near=CGAL::to_double(u);
    bool bracket=false;
    if (std::isfinite(near) && near>=0.) {
        if (u==FT(near)) return negative ? -near : near;
        if (u<FT(near) && near>0.) {
            hi=near;
            lo=std::nextafter(near,0.);
            bracket=!(u<FT(lo));
        } else if (u>FT(near) && near<cap) {
            lo=near;
            hi=std::nextafter(near,cap);
            bracket=!(u>FT(hi));
        }
    }
    if (!bracket) {
        std::uint64_t l=0,r=std::bit_cast<std::uint64_t>(cap);
        while (r-l>1) {
            const auto mid=l+(r-l)/2;
            if (u<FT(std::bit_cast<double>(mid))) r=mid; else l=mid;
        }
        lo=std::bit_cast<double>(l); hi=std::bit_cast<double>(r);
    }
    const FT midpoint=(FT(lo)+FT(hi))/FT(2);
    const double chosen=(u>midpoint || (u==midpoint && (std::bit_cast<std::uint64_t>(lo)&1)))?hi:lo;
    return negative ? -chosen : chosen;
}

template<class List>
auto csr(const List& lists)
{
    Eigen::VectorXi offsets(lists.size()+1);
    std::vector<int> flat;
    offsets[0]=0;
    for (std::size_t i=0;i<lists.size();++i) {
        if (lists[i].size()>static_cast<std::size_t>((std::numeric_limits<int>::max)())-flat.size())
            throw std::overflow_error("Curved arrangement references exceed int32 offsets");
        flat.insert(flat.end(),lists[i].begin(),lists[i].end());
        offsets[i+1]=static_cast<int>(flat.size());
    }
    Eigen::VectorXi ids(flat.size());
    std::copy(flat.begin(),flat.end(),ids.data());
    return std::make_tuple(std::move(offsets),std::move(ids));
}

class CircularArrangement2 {
    Arr arr_;
    std::vector<Vtx> vertices_;
    std::vector<Edge> edges_;
    std::vector<Face> faces_;
    std::vector<std::vector<int>> edge_sources_;
    std::map<const void*,int> vertex_ids_,halfedge_ids_,face_ids_;

    int vid(const Vtx& x) const {return vertex_ids_.at(key(x));}
    int hid(const Edge& x) const {return halfedge_ids_.at(key(x));}
    int fid(const Face& x) const {return face_ids_.at(key(x));}

    static int kind(const Edge& e)
    {
        const auto& c=e->curve();
        const int orient=static_cast<int>(c.orientation());
        if (orient==0) return 0;
        return e->source()->point().equals(c.source()) ? orient : -orient;
    }

    void index()
    {
        const auto cap=static_cast<std::size_t>((std::numeric_limits<int>::max)());
        if (arr_.number_of_vertices()>cap || arr_.number_of_halfedges()>cap || arr_.number_of_faces()>cap)
            throw std::overflow_error("Curved arrangement exceeds int32 indices");
        for (auto it=arr_.vertices_begin();it!=arr_.vertices_end();++it) vertices_.emplace_back(it);
        const auto compare=arr_.geometry_traits()->compare_xy_2_object();
        std::sort(vertices_.begin(),vertices_.end(),[&](const Vtx& a,const Vtx& b){
            return compare(a->point(),b->point())==CGAL::SMALLER;
        });
        for (std::size_t i=0;i<vertices_.size();++i) vertex_ids_.emplace(key(vertices_[i]),static_cast<int>(i));
        for (auto it=arr_.edges_begin();it!=arr_.edges_end();++it) {
            Edge e=it;
            if (vid(e->source())>vid(e->target())) e=e->twin();
            edges_.push_back(e);
        }
        auto end=[&](const Edge& e){return std::make_tuple(vid(e->source()),vid(e->target()),kind(e));};
        std::sort(edges_.begin(),edges_.end(),[&](const Edge& a,const Edge& b){
            const auto u=end(a),v=end(b);
            if (u!=v) return u<v;
            if (std::get<2>(u)==0) return false;
            const auto c=a->curve().supporting_circle(), d=b->curve().supporting_circle();
            if (c.center().x()!=d.center().x()) return c.center().x()<d.center().x();
            if (c.center().y()!=d.center().y()) return c.center().y()<d.center().y();
            return c.squared_radius()<d.squared_radius();
        });
        for (std::size_t i=0;i<edges_.size();++i) {
            const auto e=edges_[i];
            halfedge_ids_.emplace(key(e),static_cast<int>(2*i));
            halfedge_ids_.emplace(key(e->twin()),static_cast<int>(2*i+1));
            const auto& data=e->curve().data();
            edge_sources_.emplace_back(data.begin(),data.end());
            std::sort(edge_sources_.back().begin(),edge_sources_.back().end());
        }
        faces_.push_back(arr_.unbounded_face());
        for (auto it=arr_.faces_begin();it!=arr_.faces_end();++it)
            if (!it->is_unbounded()) faces_.emplace_back(it);
        for (std::size_t i=0;i<faces_.size();++i) face_ids_.emplace(key(faces_[i]),static_cast<int>(i));
    }

public:
    CircularArrangement2(Rows segments,Rows arcs)
    {
        const auto cap=(std::numeric_limits<int>::max)();
        if (segments.rows()>cap || arcs.rows()>cap-segments.rows()
            || arcs.cols()!=6 || !arcs.allFinite())
            throw std::invalid_argument("Expected finite circular arc triples and int32 source indices");
        const auto lines=planar::read_segments(segments);
        std::vector<Traits::Curve_2> curves;
        curves.reserve(lines.size()+arcs.rows());
        for (std::size_t i=0;i<lines.size();++i) curves.emplace_back(Base::Curve_2(lines[i]),static_cast<int>(i));
        for (Eigen::Index i=0;i<arcs.rows();++i) {
            const K::Point_2 a(arcs(i,0),arcs(i,1)), m(arcs(i,2),arcs(i,3)), b(arcs(i,4),arcs(i,5));
            if (CGAL::orientation(a,m,b)==CGAL::COLLINEAR)
                throw std::invalid_argument("A circular arc needs three distinct noncollinear points");
            curves.emplace_back(Base::Curve_2(a,m,b),static_cast<int>(lines.size()+i));
        }
        if (!curves.empty()) CGAL::insert(arr_,curves.begin(),curves.end());
        index();
    }

    auto geometry() const
    {
        compas::RowMatrixXd V(vertices_.size(),2);
        std::set<std::array<double,2>> rounded;
        for (std::size_t i=0;i<vertices_.size();++i) {
            const auto& p=vertices_[i]->point();
            const std::array<double,2> value{round_exact(p.x()),round_exact(p.y())};
            if (!rounded.insert(value).second)
                throw std::overflow_error("Distinct circular arrangement vertices collide at float64 precision");
            V.row(i)<<value[0],value[1];
        }
        compas::RowMatrixXi H(2*edges_.size(),6);
        Eigen::VectorXi Kinds(edges_.size());
        compas::RowMatrixXd C(edges_.size(),3);
        auto write=[&](const Edge& e){
            H.row(hid(e))<<vid(e->source()),vid(e->target()),hid(e->twin()),
                         hid(e->next()),hid(e->prev()),fid(e->face());
        };
        for (std::size_t i=0;i<edges_.size();++i) {
            const auto e=edges_[i];
            write(e);write(e->twin());
            Kinds[i]=kind(e);
            if (Kinds[i]==0) {
                C.row(i).setConstant(std::numeric_limits<double>::quiet_NaN());
            } else {
                const auto c=e->curve().supporting_circle();
                const double x=round_exact(c.center().x()),y=round_exact(c.center().y());
                const double r=round_exact(CGAL::make_sqrt(c.squared_radius()));
                if (r<=0.) throw std::overflow_error("Circular arrangement radius is not representable");
                C.row(i)<<x,y,r;
            }
        }
        auto [so,si]=csr(edge_sources_);
        return std::make_tuple(std::move(V),std::move(H),std::move(Kinds),std::move(C),
                               static_cast<int>(faces_.size()),std::move(so),std::move(si));
    }

    auto locate(Rows xy) const
    {
        if (xy.cols()!=2 || !xy.allFinite() || xy.rows()>(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite Nx2 query coordinates");
        CGAL::Arr_walk_along_line_point_location<Arr> locate(arr_);
        compas::RowMatrixXi result(xy.rows(),2);
        std::vector<std::vector<int>> ids(xy.rows());
        for (Eigen::Index i=0;i<xy.rows();++i) {
            const Point q(FT(xy(i,0)),FT(xy(i,1)));
            const auto cell=locate.locate(q);
            if (const auto* f=std::get_if<Face>(&cell)) {
                result.row(i)<<2,fid(*f);
            } else if (const auto* e=std::get_if<Edge>(&cell)) {
                const int id=hid(*e)/2;
                result.row(i)<<1,id;
                ids[i]=edge_sources_[id];
            } else if (const auto* v=std::get_if<Vtx>(&cell)) {
                result.row(i)<<0,vid(*v);
                std::set<int> sources;
                auto h=(*v)->incident_halfedges();
                const auto first=h;
                do {
                    const auto& current=edge_sources_[hid(h)/2];
                    sources.insert(current.begin(),current.end());
                } while (++h!=first);
                ids[i].assign(sources.begin(),sources.end());
            } else throw std::runtime_error("Could not locate query in CGAL circular arrangement");
        }
        auto [so,si]=csr(ids);
        return std::make_tuple(std::move(result),std::move(so),std::move(si));
    }
};
}

NB_MODULE(_circular_arrangement,m)
{
    nb::class_<CircularArrangement2>(m,"CircularArrangement2")
        .def(nb::init<Rows,Rows>(),"segments"_a,"arcs"_a)
        .def("get_geometry",&CircularArrangement2::geometry)
        .def("locate",&CircularArrangement2::locate,"xy"_a);
}
