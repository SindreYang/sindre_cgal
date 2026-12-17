// 定向双曲属二 Bolza 曲面上的周期 Delaunay；仅此目标启用 CGAL 附带的 CORE。
#include "compas.h"
#include "hyperbolic_geometry.h"
#include <CGAL/Periodic_4_hyperbolic_Delaunay_triangulation_2.h>
#include <CGAL/Periodic_4_hyperbolic_Delaunay_triangulation_traits_2.h>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Traits = CGAL::Periodic_4_hyperbolic_Delaunay_triangulation_traits_2<>;
using Tri = CGAL::Periodic_4_hyperbolic_Delaunay_triangulation_2<Traits>;
using Point = Tri::Point;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;

auto build(Rows points,Tri& tr,std::map<Tri::Face_handle,int>& face_ids)
{
    if (points.cols()!=2 || !points.allFinite() || points.rows()>4096)
        throw std::invalid_argument("Expected up to 4096 finite (x,y) rows");
    Traits traits;
    auto inside = traits.side_of_original_octagon_object();
    const auto lift = traits.construct_hyperbolic_point_2_object();
    const auto compare = [](const Point& a, const Point& b) {return CGAL::compare_xy(a,b)==CGAL::SMALLER;};
    std::map<Point,int,decltype(compare)> point_ids(compare);
    std::vector<Point> unique;
    std::vector<int> first_source;
    Eigen::VectorXi input_vertex(points.rows());

    for (int i=0; i<points.rows(); ++i) {
        const Point p(points(i,0),points(i,1));
        if (p.x()*p.x()+p.y()*p.y()>=Traits::FT(1) || inside(p)!=CGAL::ON_BOUNDED_SIDE)
            throw std::invalid_argument("Each point must be strictly inside the Bolza fundamental octagon");
        const auto [it,inserted] = point_ids.emplace(p,static_cast<int>(unique.size()));
        if (inserted) {
            unique.push_back(p);
            first_source.push_back(i);
        }
        input_vertex(i)=it->second;
    }

    // 批量接口按顶点数增量计数，不能识别与用户点重合而变成真实点的辅助顶点。
    Tri::Face_handle hint;
    for (const auto& p : unique) {
        const auto v=tr.insert(p,hint);
        if (v==Tri::Vertex_handle() || v->point()!=p)
            throw std::runtime_error("CGAL did not insert a distinct interior site");
        hint=v->face();
    }
    tr.try_to_remove_dummy_vertices();
    if (!tr.is_valid() || tr.number_of_vertices()+2+tr.number_of_faces()!=tr.number_of_edges()
        || 3*tr.number_of_faces()!=2*tr.number_of_edges())
        throw std::runtime_error("CGAL produced invalid closed genus-2 periodic topology");

    const int nv=static_cast<int>(tr.number_of_vertices()), nf=static_cast<int>(tr.number_of_faces());
    compas::RowMatrixXd vertices(nv,2), lifted(nf,6);
    Eigen::VectorXi vertex_source=Eigen::VectorXi::Constant(nv,-1);
    compas::RowMatrixXi faces(nf,3), adjacent(nf,3), adjacent_sides(nf,3);
    std::map<Tri::Vertex_handle,int> vertex_ids;
    int next_dummy=static_cast<int>(unique.size());

    const auto output_point = [](compas::RowMatrixXd& matrix, int row, int col, const Point& p) {
        const double x=CGAL::to_double(p.x()), y=CGAL::to_double(p.y());
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::runtime_error("Periodic chart coordinates are not finite");
        matrix(row,col)=x;
        matrix(row,col+1)=y;
    };

    for (auto v=tr.vertices_begin(); v!=tr.vertices_end(); ++v) {
        const auto known=point_ids.find(v->point());
        const int id=known==point_ids.end()?next_dummy++:known->second;
        if (id<0 || id>=nv || !vertex_ids.emplace(v,id).second)
            throw std::runtime_error("Unexpected CGAL vertex indexing");
        if (known!=point_ids.end()) {
            vertex_source(id)=first_source.at(static_cast<std::size_t>(id));
            vertices.row(id)=points.row(vertex_source(id));
        } else {
            output_point(vertices,id,0,v->point());
        }
    }
    if (next_dummy!=nv || nv-static_cast<int>(unique.size())!=tr.number_of_dummy_points()
        || (vertex_source.head(static_cast<int>(unique.size())).array()<0).any())
        throw std::runtime_error("CGAL vertex and dummy provenance do not match");

    int i=0;
    for (auto f=tr.faces_begin(); f!=tr.faces_end(); ++f) face_ids.emplace(f,i++);
    for (auto f=tr.faces_begin(); f!=tr.faces_end(); ++f) {
        const int fi=face_ids.at(f);
        for (int c=0; c<3; ++c) {
            faces(fi,c)=vertex_ids.at(f->vertex(c));
            const auto neighbor=f->neighbor(c);
            const int mirror=tr.mirror_index(f,c);
            if (mirror<0 || mirror>=3 || neighbor->neighbor(mirror)!=f
                || f->vertex((c+1)%3)!=neighbor->vertex((mirror+2)%3)
                || f->vertex((c+2)%3)!=neighbor->vertex((mirror+1)%3))
                throw std::runtime_error("CGAL face-to-face pairing does not close");
            adjacent(fi,c)=face_ids.at(neighbor);
            adjacent_sides(fi,c)=mirror;
            output_point(lifted,fi,2*c,lift(f->vertex(c)->point(),f->translation(c)));
        }
    }
    return std::make_tuple(vertices,vertex_source,input_vertex,faces,adjacent,adjacent_sides,lifted);
}

using Topology=std::tuple<compas::RowMatrixXd,Eigen::VectorXi,Eigen::VectorXi,compas::RowMatrixXi,
      compas::RowMatrixXi,compas::RowMatrixXi,compas::RowMatrixXd>;
class BolzaState {
    Tri tr_;
    std::map<Tri::Face_handle,int> ids_;
    Topology data_;
    std::vector<Tri::Face_handle> faces_;

    Point query(const Eigen::Vector2d& p) const
    {
        if(!p.allFinite()) throw std::invalid_argument("Expected a finite Bolza site");
        Point q(p.x(),p.y());
        const bool inside=tr_.geom_traits().side_of_original_octagon_object()(q)==CGAL::ON_BOUNDED_SIDE;
        if(!inside || q.x()*q.x()+q.y()*q.y()>=Traits::FT(1))
            throw std::invalid_argument("Query must be strictly inside the Bolza fundamental octagon");
        return q;
    }
    Tri::Face_handle face(int i) const
    {
        if(i<0 || i>=static_cast<int>(faces_.size())) throw std::out_of_range("Unknown Bolza face row");
        return faces_[i];
    }
    Point dual_center(Tri::Face_handle f) const
    {
        // 6.2.1 的 dual 转发把周期坐标交给了三参数的外心函数。
        // 先用原生周期 traits 提升到同一图幅，再调用该精确外心。
        const auto& traits=tr_.geom_traits();
        const auto lift=traits.construct_hyperbolic_point_2_object();
        const auto local=[&](int i) {return lift(f->vertex(i)->point(),f->translation(i));};
        return traits.construct_hyperbolic_circumcenter_2_object()(local(0),local(1),local(2));
    }
public:
    explicit BolzaState(Rows raw):data_(build(raw,tr_,ids_)),faces_(ids_.size())
    {
        for(const auto& [f,i]:ids_) faces_[i]=f;
    }
    Topology topology() const {return data_;}
    bool valid() const {return tr_.is_valid();}

    auto locate(const Eigen::Vector2d& xy) const
    {
        const Point q=query(xy);
        Tri::Locate_type type=Tri::FACE;
        Tri::Hyperbolic_translation place;
        int slot=-1;
        const auto f=tr_.hyperbolic_periodic_locate(q,type,slot,place);
        if(f==Tri::Face_handle()) throw std::runtime_error("CGAL could not locate the interior Bolza query");
        const int fid=ids_.at(f);
        const auto lift=tr_.geom_traits().construct_hyperbolic_point_2_object();
        const auto side=tr_.geom_traits().side_of_oriented_hyperbolic_segment_2_object();
        const std::array<Point,3> corners={lift(f->vertex(0)->point(),place*f->translation(0)),
                                           lift(f->vertex(1)->point(),place*f->translation(1)),
                                           lift(f->vertex(2)->point(),place*f->translation(2))};
        // CGAL 在 release 跨图幅分支不重填索引。使用同一个原生双曲谓词重算。
        auto fids=std::get<3>(data_).row(fid);
        for(int i=0;i<3;++i) if(q==corners[i]) {
            Eigen::VectorXi out(1);out(0)=fids(i);
            return std::make_tuple(0,fid,i,std::move(out));
        }
        int boundary=-1;
        for(int i=0;i<3;++i) {
            const auto& a=corners[(i+1)%3]; const auto& b=corners[(i+2)%3];
            const auto sign=side(a,b,q);
            if(sign==CGAL::ON_ORIENTED_BOUNDARY) boundary=i;
            else if(sign!=side(a,b,corners[i])) throw std::runtime_error("Located Bolza chart does not contain its query");
        }
        if(boundary>=0) {
            Eigen::VectorXi out(2);out<<fids((boundary+1)%3),fids((boundary+2)%3);
            return std::make_tuple(1,fid,boundary,std::move(out));
        }
        Eigen::VectorXi out=fids.transpose();
        return std::make_tuple(2,fid,-1,std::move(out));
    }

    Eigen::VectorXi conflicts(const Eigen::Vector2d& xy) const
    {
        const auto p=query(xy);
        std::vector<Tri::Face_handle> native;
        tr_.find_conflicts(p,std::back_inserter(native));
        std::vector<int> result;
        for(const auto& f:native) result.push_back(ids_.at(f));
        std::sort(result.begin(),result.end());
        Eigen::VectorXi out(result.size());
        for(Eigen::Index i=0;i<out.size();++i) out(i)=result[i];
        return out;
    }

    Eigen::RowVector2d get_dual_face(int id) const
    {
        return hyperbolic_geometry::preview(dual_center(face(id)));
    }

    hyperbolic_geometry::Segment get_dual_edge(int id,int side) const
    {
        const auto f=face(id);
        if(side<0 || side>=3) throw std::invalid_argument("Unknown Bolza face side");
        // 精确同一图幅四点谓词，绕开两套多层根式外心之间的相等/共线判断。
        const auto& traits=tr_.geom_traits();
        const auto lift=traits.construct_hyperbolic_point_2_object();
        const auto local=[&](int i) {return lift(f->vertex(i)->point(),f->translation(i));};
        const Point p=local((side+1)%3),q=local((side+2)%3),r=local(side);
        const auto n=f->neighbor(side);
        const int j=tr_.mirror_index(f,side);
        const Point s=lift(n->vertex(j)->point(),tr_.neighbor_translation(f,side)*n->translation(j));
        const auto relation=traits.side_of_oriented_circle_2_object()(p,q,r,s);
        if(relation==CGAL::ON_ORIENTED_BOUNDARY) return hyperbolic_geometry::singleton(dual_center(f));
        if(relation!=CGAL::ON_NEGATIVE_SIDE) throw std::runtime_error("Invalid local Delaunay neighborhood in periodic chart");
        const auto bisector=typename Traits::Construct_hyperbolic_bisector_2(traits);
        return hyperbolic_geometry::export_segment(bisector(p,q,r,s));
    }
};

auto triangulate(Rows raw)
{
    Tri tr;
    std::map<Tri::Face_handle,int> faces;
    return build(raw,tr,faces);
}
}

NB_MODULE(_bolza_triangulation, m)
{
    m.def("triangulate",&triangulate,"points"_a);
    nb::class_<BolzaState>(m,"BolzaState")
        .def(nb::init<Rows>())
        .def("topology",&BolzaState::topology)
        .def("valid",&BolzaState::valid)
        .def("locate",&BolzaState::locate)
        .def("conflicts",&BolzaState::conflicts)
        .def("dual_face",&BolzaState::get_dual_face)
        .def("dual_edge",&BolzaState::get_dual_edge);
}
