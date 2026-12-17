// CGAL 6.2.1 动态二维周期 Delaunay 几何输出，不暴露可失效的原生句柄。
#include "periodic_state.h"
#include <CGAL/Periodic_2_Delaunay_triangulation_2.h>
#include <CGAL/Periodic_2_Delaunay_triangulation_traits_2.h>
#include <iterator>

namespace {
using namespace periodic;
using P=K::Point_2;
using Tri=CGAL::Periodic_2_Delaunay_triangulation_2<CGAL::Periodic_2_Delaunay_triangulation_traits_2<K>>;

class PeriodicDelaunay2 {
    SiteTable<2,P,K::Less_xy_2> sites_;
    Tri tri_;

    auto vertex(const P& p) const
    {
        Tri::Locate_type type;
        int local=-1;
        const auto face=tri_.locate(p,type,local);
        if (type!=Tri::VERTEX) throw std::logic_error("Active periodic point has no vertex");
        return tri_.get_original_vertex(face->vertex(local));
    }

    template<int N,class It>
    auto collect(It start,It end) const
    {
        PackedSimplices<2,N> packed;
        for (auto it=start;it!=end;++it) {
            if constexpr (N==1)
                packed.append(std::array{*it},[this](const P& p) { return sites_.id(p); });
            else
                packed.append(*it,[this](const P& p) { return sites_.id(p); });
        }
        return packed.finish();
    }

    auto predicate_points(const Matrix& query,int face,int mode,const Indices& shift) const
    {
        if (face<0 || shift.rows()!=1 || shift.cols()!=2)
            throw std::invalid_argument("Expected one stored-face row and a 2D integer offset");
        const auto which=iterator_mode<Tri>(mode);
        auto it=tri_.periodic_triangles_begin(which);
        const auto end=tri_.periodic_triangles_end(which);
        while (face>0 && it!=end) { --face; ++it; }
        if (it==end) throw std::invalid_argument("Periodic face row outside current enumeration");
        const auto simplex=*it;
        std::array<P,4> p;
        for (int i=0;i<3;++i) p[i]=tri_.point(simplex[i]);
        p[3]=sites_.lift(sites_.point(query),Tri::Offset(shift(0,0),shift(0,1)));
        return p;
    }

public:
    PeriodicDelaunay2(const Matrix& points,const Matrix& origin,double period):sites_(origin,period)
    {
        if (points.cols()!=2 || points.rows()>(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected an (N,2) array of periodic points");
        std::vector<P> values;
        values.reserve(points.rows());
        for (Eigen::Index i=0;i<points.rows();++i) {
            const auto point=sites_.point(points,i);
            sites_.add(point);
            values.push_back(point);
        }
        if (!values.empty()) tri_.insert(values.begin(),values.end());
    }

    int insert(const Matrix& pos)
    {
        const auto p=sites_.point(pos);
        const auto id=sites_.add(p);
        try { tri_.insert(p); }
        catch (...) { sites_.erase(id); throw; }
        return id;
    }
    void remove(int id)
    {
        tri_.remove(vertex(sites_.get(id)));
        sites_.erase(id);
    }
    void move(int id,const Matrix& pos)
    {
        const auto old=sites_.get(id);
        const auto point=sites_.point(pos);
        if (point==old) return;
        sites_.check_new(point);
        // 原生位移同样采用先插入、再移除；插入可能换覆盖，重新取得旧句柄。
        tri_.insert(point);
        tri_.remove(vertex(old));
        sites_.move(id,old,point);
    }

    auto get_cover() const
    {
        const auto sheets=tri_.number_of_sheets();
        return std::make_tuple(sheets[0]*sheets[1],tri_.is_triangulation_in_1_sheet());
    }
    void set_cover(int sheets)
    {
        if (sheets!=1 && sheets!=9) throw std::invalid_argument("Expected 1 or 9 periodic sheets");
        if (tri_.number_of_vertices()==0) throw std::invalid_argument("Cannot convert an empty periodic triangulation");
        if (sheets==1 && !tri_.is_1_cover()) {
            if (!tri_.is_triangulation_in_1_sheet())
                throw std::invalid_argument("Periodic triangulation is not representable in one sheet");
            tri_.convert_to_1_sheeted_covering();
        } else if (sheets==9 && tri_.is_1_cover()) tri_.convert_to_9_sheeted_covering();
    }

    std::tuple<Indices,Indices> get_simplices(int dimension,int mode) const
    {
        const auto which=iterator_mode<Tri>(mode);
        switch (dimension) {
        case 0: return collect<1>(tri_.periodic_points_begin(which),tri_.periodic_points_end(which));
        case 1: return collect<2>(tri_.periodic_segments_begin(which),tri_.periodic_segments_end(which));
        case 2: return collect<3>(tri_.periodic_triangles_begin(which),tri_.periodic_triangles_end(which));
        default: throw std::invalid_argument("Expected 2D periodic simplex dimension 0, 1, or 2");
        }
    }

    auto locate(const Matrix& pos) const
    {
        const auto p=sites_.point(pos);
        Tri::Locate_type type=Tri::EMPTY;
        int local=-1;
        PackedSimplices<2,3> packed;
        if (tri_.number_of_vertices()!=0) {
            const auto face=tri_.locate(p,type,local);
            packed.append(tri_.periodic_triangle(face),[this](const P& q) { return sites_.id(q); });
        }
        auto [ids,off]=packed.finish();
        return std::make_tuple(static_cast<int>(type),(type==Tri::VERTEX || type==Tri::EDGE)?local:-1,
                               std::move(ids),std::move(off));
    }
    int nearest(const Matrix& pos) const
    {
        const auto p=sites_.point(pos);
        // CGAL 6.2.1 的 nearest_vertex 比较裸坐标且零维返回空句柄。
        // 在精确基本方格逐轴计算最短周期差，编号顺序打破等距。
        const auto wrapped=[](const K::FT& a,const K::FT& b) -> K::FT {
            const K::FT d=CGAL::abs(a-b);
            return d<=K::FT(1)/K::FT(2) ? d : K::FT(1)-d;
        };
        int best=-1;
        K::FT distance(0);
        for (const auto& [id,q]:sites_.entries()) {
            const K::FT dx=wrapped(p.x(),q.x()),dy=wrapped(p.y(),q.y());
            const K::FT next=dx*dx+dy*dy;
            if (best<0 || next<distance) {
                best=id;
                distance=next;
                if (distance==0) break;
            }
        }
        return best;
    }
    int circle_side(const Matrix& pos,int face,int mode,const Indices& shift) const
    {
        const auto p=predicate_points(pos,face,mode,shift);
        return static_cast<int>(K().side_of_oriented_circle_2_object()(p[0],p[1],p[2],p[3]));
    }
    int face_side(const Matrix& pos,int face,int mode,const Indices& shift) const
    {
        const auto p=predicate_points(pos,face,mode,shift);
        return static_cast<int>(K::Triangle_2(p[0],p[1],p[2]).oriented_side(p[3]));
    }

    auto conflicts(const Matrix& pos) const
    {
        const auto p=sites_.point(pos);
        std::vector<Tri::Face_handle> faces;
        std::vector<Tri::Edge> edges;
        if (tri_.number_of_vertices()!=0)
            tri_.get_conflicts_and_boundary(p,std::back_inserter(faces),std::back_inserter(edges));
        PackedSimplices<2,3> conflict;
        PackedSimplices<2,2> boundary;
        const auto id=[this](const P& q) { return sites_.id(q); };
        for (const auto& f:faces) conflict.append(tri_.periodic_triangle(f),id);
        for (const auto& e:edges) boundary.append(tri_.periodic_segment(e),id);
        return std::make_tuple(conflict.finish(),boundary.finish());
    }

    Matrix get_dual_points(bool stored) const
    {
        const auto mode=stored?Tri::STORED:Tri::UNIQUE;
        Matrix points(stored?tri_.number_of_stored_faces():tri_.number_of_faces(),2);
        Eigen::Index i=0;
        for (auto it=tri_.periodic_triangles_begin(mode);it!=tri_.periodic_triangles_end(mode);++it,++i) {
            if (i>=points.rows()) throw std::runtime_error("Unexpected periodic face count");
            const auto face=it.get_face();
            const auto translation=(*it)[0].second-tri_.periodic_point(face,0).second;
            const auto p=sites_.lift(tri_.dual(face),translation);
            for (int a=0;a<2;++a) points(i,a)=sites_.physical(p,a);
        }
        if (i!=points.rows()) throw std::runtime_error("Unexpected periodic face count");
        return points;
    }
    Matrix get_dual_segments(bool stored) const
    {
        const auto mode=stored?Tri::STORED:Tri::UNIQUE;
        Matrix out(stored?tri_.number_of_stored_edges():tri_.number_of_edges(),4);
        Eigen::Index i=0;
        for (auto it=tri_.periodic_segments_begin(mode);it!=tri_.periodic_segments_end(mode);++it,++i) {
            if (i>=out.rows()) throw std::runtime_error("Unexpected periodic edge count");
            const auto edge=*it.get_edge();
            // CGAL 为相邻外接圆心匹配周期偏移；保留匹配后的两端坐标。
            const auto dual=tri_.dual(edge);
            for (int a=0;a<2;++a) {
                out(i,a)=sites_.physical(dual.source(),a);
                out(i,a+2)=sites_.physical(dual.target(),a);
            }
        }
        if (i!=out.rows()) throw std::runtime_error("Unexpected periodic edge count");
        return out;
    }
};
} // namespace

NB_MODULE(_periodic_triangulation_2,m)
{
    nb::class_<PeriodicDelaunay2>(m,"PeriodicDelaunay2")
        .def(nb::init<const Matrix&,const Matrix&,double>())
        .def("insert",&PeriodicDelaunay2::insert)
        .def("remove",&PeriodicDelaunay2::remove)
        .def("move",&PeriodicDelaunay2::move)
        .def("get_cover",&PeriodicDelaunay2::get_cover)
        .def("set_cover",&PeriodicDelaunay2::set_cover)
        .def("get_simplices",&PeriodicDelaunay2::get_simplices)
        .def("locate",&PeriodicDelaunay2::locate)
        .def("nearest",&PeriodicDelaunay2::nearest)
        .def("circle_side",&PeriodicDelaunay2::circle_side)
        .def("face_side",&PeriodicDelaunay2::face_side)
        .def("conflicts",&PeriodicDelaunay2::conflicts)
        .def("get_dual_points",&PeriodicDelaunay2::get_dual_points)
        .def("get_dual_segments",&PeriodicDelaunay2::get_dual_segments);
}
