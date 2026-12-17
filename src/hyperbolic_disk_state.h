// 稳定站点编号与原生双曲 Delaunay 持久状态，模板可用于两种 CGAL 精确 traits。
#pragma once
#include "hyperbolic_geometry.h"
#include <CGAL/Hyperbolic_Delaunay_triangulation_2.h>
#include <map>
#include <set>

namespace hyperbolic_disk {
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using V=Eigen::Vector2d;
using I=Eigen::VectorXi;
using D=compas::RowMatrixXd;
using M=compas::RowMatrixXi;

template<class Traits>
class Disk {
    using Tri=CGAL::Hyperbolic_Delaunay_triangulation_2<Traits>;
    using Point=typename Tri::Point;
    using FT=typename Traits::FT;
    using Vertex=typename Tri::Vertex_handle;
    using Face=typename Tri::Face_handle;
    using Edge=typename Tri::Edge;
    using Locate=typename Tri::Locate_type;
    struct Less {
        bool operator()(const Point& a,const Point& b) const {return CGAL::compare_xy(a,b)==CGAL::SMALLER;}
    };
    Tri tr_;
    std::map<Point,int,Less> ids_;
    std::map<int,Vertex> sites_;
    int next_=0;

    static Point point(const V& row)
    {
        if(!row.allFinite()) throw std::invalid_argument("A hyperbolic point must be finite");
        const FT x(row.x()),y(row.y());
        if(x*x+y*y>=FT(1)) throw std::invalid_argument("A site must stay strictly inside the Poincare disk");
        return Point(x,y);
    }
    std::vector<Face> faces() const
    {
        std::vector<Face> all;
        for(auto it=tr_.hyperbolic_faces_begin();it!=tr_.hyperbolic_faces_end();++it) all.push_back(it);
        return all;
    }
    std::vector<Edge> edges() const
    {
        std::vector<Edge> all;
        for(auto it=tr_.hyperbolic_edges_begin();it!=tr_.hyperbolic_edges_end();++it) all.push_back(*it);
        return all;
    }
    Eigen::Vector3i face_ids(Face f) const
    {
        return {ids_.at(f->vertex(0)->point()),ids_.at(f->vertex(1)->point()),ids_.at(f->vertex(2)->point())};
    }
    int native_id(Vertex v) const {return ids_.at(v->point());}

public:
    explicit Disk(Rows rows) { insert(rows); }

    I insert(Rows xyz)
    {
        if(xyz.cols()!=2 || xyz.rows()>4096 || xyz.rows()+sites_.size()>4096 || xyz.rows()+next_>1'000'000)
            throw std::invalid_argument("Invalid disk coordinate or site budget");
        std::vector<Point> pending;
        for(Eigen::Index i=0;i<xyz.rows();++i) pending.push_back(point(xyz.row(i).transpose()));
        I out(pending.size());
        for(std::size_t i=0;i<pending.size();++i) {
            const auto& p=pending[i];
            const auto [where,fresh]=ids_.emplace(p,next_);
            if(fresh) {
                const auto v=tr_.insert(p);
                if(v==Vertex() || v->point()!=p) {
                    ids_.erase(where);
                    throw std::runtime_error("CGAL did not preserve a valid distinct hyperbolic input site");
                }
                sites_.emplace(next_,v);
                ++next_;
            }
            out(i)=where->second;
        }
        return out;
    }

    void remove(const I& ids)
    {
        std::set<int> unique;
        for(Eigen::Index i=0;i<ids.size();++i)
            if(!sites_.count(ids(i)) || !unique.insert(ids(i)).second)
                throw std::invalid_argument("Unknown or repeated hyperbolic site ID");
        for(int id:unique) {
            auto v=sites_.at(id);
            auto p=v->point();
            tr_.remove(v);
            sites_.erase(id);ids_.erase(p);
        }
    }

    bool valid() {return tr_.is_valid();}

    auto topology() const
    {
        auto fs=faces();auto es=edges();
        D p(sites_.size(),2);I ids(p.rows());
        M f(fs.size(),3),e(es.size(),2);
        int row=0;
        for(const auto& [id,v]:sites_) {ids(row)=id;p.row(row++)=hyperbolic_geometry::preview(v->point());}
        for(std::size_t i=0;i<fs.size();++i) f.row(i)=face_ids(fs[i]).transpose();
        for(std::size_t i=0;i<es.size();++i) {
            const auto [face,edge]=es[i];
            e(i,0)=native_id(face->vertex(tr_.ccw(edge)));e(i,1)=native_id(face->vertex(tr_.cw(edge)));
        }
        return std::make_tuple(std::move(ids),std::move(p),std::move(f),std::move(e));
    }

    auto locate(const V& where) const
    {
        const auto p=point(where);
        Locate type=Tri::OUTSIDE_AFFINE_HULL;
        int i=-1;
        const auto initial=tr_.locate(p,type,i);
        I ids;
        if (type==Tri::VERTEX) {
            ids.resize(1);ids(0)=ids_.at(p);
            return std::make_tuple(static_cast<int>(type),-1,ids);
        }
        if(tr_.dimension()<2) return std::make_tuple(static_cast<int>(type),-1,ids);
        const auto fs=faces();
        auto examine=[&](int fi) {
            const auto f=fs[fi];
            auto site=[&](int j){return f->vertex(j)->point();};
            const auto side=tr_.geom_traits().side_of_oriented_hyperbolic_segment_2_object();
            // 只里侧成立的支撑测地线命中才属于有限边，而不是整个延长线。
            int boundary=-1;
            for(int j=0;j<3;++j) {
                const auto a=site(tr_.ccw(j)),b=site(tr_.cw(j));
                const auto q=side(a,b,p),inner=side(a,b,site(j));
                if(q==CGAL::ON_ORIENTED_BOUNDARY) boundary=j;
                else if(q!=inner) return false;
            }
            type=boundary<0?Tri::FACE:Tri::EDGE;
            i=boundary;
            return true;
        };
        // 6.2.1 在欧式边另一侧命中时原生 locate 可能返回本侧面；
        // 用公开的原生有向双曲测地线谓词逐边复核，不用欧式重心猜测。
        const auto start=std::find(fs.begin(),fs.end(),initial);
        int seen=-1;
        if(start!=fs.end() && examine(static_cast<int>(start-fs.begin()))) seen=static_cast<int>(start-fs.begin());
        for(std::size_t f=0;seen<0 && f<fs.size();++f)
            if(examine(static_cast<int>(f))) seen=static_cast<int>(f);
        if(seen<0) return std::make_tuple(static_cast<int>(Tri::OUTSIDE_CONVEX_HULL),-1,ids);
        const auto all=face_ids(fs[seen]);
        if(type==Tri::EDGE && i>=0 && i<3) {
            ids.resize(2);ids<<all(tr_.ccw(i)),all(tr_.cw(i));
        } else if(type==Tri::VERTEX && i>=0 && i<3) {
            ids.resize(1);ids(0)=all(i);
        } else {type=Tri::FACE;ids=all;}
        return std::make_tuple(static_cast<int>(type),seen,ids);
    }

    Eigen::RowVector2d dual_vertex(int index) const
    {
        auto f=faces();
        if(index<0||index>=static_cast<int>(f.size())) throw std::out_of_range("Hyperbolic face index is out of range");
        return hyperbolic_geometry::preview(tr_.dual(f[index]));
    }

    hyperbolic_geometry::Segment dual_edge(int index) const
    {
        auto e=edges();
        if(index<0||index>=static_cast<int>(e.size())) throw std::out_of_range("Hyperbolic edge index is out of range");
        const auto [f,i]=e[index];
        const auto n=f->neighbor(i);
        if(tr_.dimension()==2 && tr_.is_Delaunay_hyperbolic(f) && tr_.is_Delaunay_hyperbolic(n)) {
            auto p=[&](Face h,int j){return h->vertex(j)->point();};
            if(tr_.geom_traits().side_of_oriented_circle_2_object()(p(f,0),p(f,1),p(f,2),p(n,n->index(f)))==CGAL::ON_ORIENTED_BOUNDARY)
                return hyperbolic_geometry::singleton(tr_.dual(f));
        }
        return hyperbolic_geometry::export_segment(tr_.dual(e[index]));
    }

    static hyperbolic_geometry::Segment geodesic(const V& from,const V& to)
    {
        const auto pa=point(from),pb=point(to);
        if(pa==pb) throw std::invalid_argument("Geodesic endpoints must be distinct");
        Traits k;
        return hyperbolic_geometry::export_segment(k.construct_hyperbolic_segment_2_object()(pa,pb));
    }

    static std::vector<hyperbolic_geometry::Segment> triangle(Rows rows)
    {
        if(rows.rows()!=3 || rows.cols()!=2) throw std::invalid_argument("Expected three planar disk points");
        const Point a=point(rows.row(0).transpose()),b=point(rows.row(1).transpose()),c=point(rows.row(2).transpose());
        const auto klein=[](const Point& p) {
            const FT den=1+p.x()*p.x()+p.y()*p.y();return Point(2*p.x()/den,2*p.y()/den);
        };
        Traits k;
        if(k.orientation_2_object()(klein(a),klein(b),klein(c))==CGAL::COLLINEAR)
            throw std::invalid_argument("Hyperbolic triangle corners must be noncollinear");
        const auto segment=k.construct_hyperbolic_segment_2_object();
        return {hyperbolic_geometry::export_segment(segment(a,b)),
                hyperbolic_geometry::export_segment(segment(b,c)),
                hyperbolic_geometry::export_segment(segment(c,a))};
    }
};

template<class Traits>
void bind(nb::module_& m)
{
    using State=Disk<Traits>;
    nb::class_<State>(m,"Disk2")
        .def(nb::init<Rows>())
        .def("insert",&State::insert).def("remove",&State::remove).def("valid",&State::valid)
        .def("topology",&State::topology).def("locate",&State::locate)
        .def("dual_vertex",&State::dual_vertex).def("dual_edge",&State::dual_edge);
    m.def("geodesic",&State::geodesic);
    m.def("triangle",&State::triangle);
}
}
