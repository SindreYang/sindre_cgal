// 两种原生三维周期剖分共用安全句柄访问、生命周期和几何快照。
#pragma once
#include "periodic_state.h"
#include <iterator>
#include <set>
#include <type_traits>

namespace periodic {

template<class NativeTri,bool Weighted>
class PeriodicTriangulation3 {
    // 某些 CGAL 编译配置只在派生类中可见原始 periodic_locate。
    class Tri : public NativeTri {
    public:
        using NativeTri::periodic_locate;
    };
    using P=K::Point_3;
    using W=K::Weighted_point_3;
    using Point=std::conditional_t<Weighted,W,P>;
    using Offset=typename Tri::Offset;
    using Vertex=typename Tri::Vertex_handle;
    using Cell=typename Tri::Cell_handle;

    SiteTable<3,P,K::Less_xyz_3> sites_;
    std::map<int,K::FT> weights_;
    Tri tri_;

    static P bare(const Point& p)
    {
        if constexpr (Weighted) return p.point();
        else return p;
    }
    static Point to_native(const P& p,const K::FT& weight)
    {
        if constexpr (Weighted) return W(p,weight);
        else return p;
    }
    K::FT weight(double value) const
    {
        if constexpr (Weighted) return sites_.weight(value);
        else {
            if (value!=0.0) throw std::invalid_argument("Unweighted triangulation requires zero weights");
            return K::FT(0);
        }
    }
    auto point_id() const
    {
        return [this](const Point& point) { return sites_.id(bare(point)); };
    }

    Vertex vertex(const P& p) const
    {
        typename Tri::Locate_type type=Tri::EMPTY;
        int first=-1,second=-1;
        Offset query;
        const auto cell=tri_.periodic_locate(to_native(p,K::FT(0)),Offset(),query,type,first,second);
        if (type!=Tri::VERTEX || bare(cell->vertex(first)->point())!=p)
            throw std::invalid_argument("Cannot edit a hidden periodic site");
        return tri_.get_original_vertex(cell->vertex(first));
    }

    void remove_visible(int id,const Vertex& v)
    {
        if constexpr (Weighted) {
            const bool last=tri_.number_of_vertices()==1;
            tri_.remove(v);
            // CGAL 6.2.1 最后一个可见顶点走 Base::clear，不把隐藏点交给 remover。
            // 只在此分支按保留的原输入重新插入隐藏点，恢复精确的权重和稳定编号。
            if (last)
                for (const auto& [other,point]:sites_.entries())
                    if (other!=id) tri_.insert(to_native(point,weights_.at(other)));
        } else tri_.remove(v);
    }

    template<int N,class It>
    auto collect(It start,It end) const
    {
        PackedSimplices<3,N> out;
        for (auto it=start;it!=end;++it) {
            if constexpr (N==1) out.append(std::array{*it},point_id());
            else out.append(*it,point_id());
        }
        return out.finish();
    }

    auto cell_iterator(int index,int mode) const
    {
        if (index<0) throw std::invalid_argument("Periodic cell index cannot be negative");
        const auto which=iterator_mode<Tri>(mode);
        auto it=tri_.periodic_tetrahedra_begin(which);
        const auto end=tri_.periodic_tetrahedra_end(which);
        while (index>0 && it!=end) { --index; ++it; }
        if (it==end) throw std::invalid_argument("Periodic cell row outside current enumeration");
        return it;
    }

    bool can_use_one_sheet() const
    {
        // 除拓扑可表示性外，还须符合 Delaunay 长边或 Regular 正交球的覆盖守卫。
        return tri_.is_1_cover() ||
            (tri_.is_extensible_triangulation_in_1_sheet_h1() && tri_.is_triangulation_in_1_sheet());
    }

    Matrix coordinates(const std::vector<P>& points) const
    {
        Matrix out(points.size(),3);
        for (Eigen::Index i=0;i<out.rows();++i)
            for (int a=0;a<3;++a) out(i,a)=sites_.physical(points[i],a);
        return out;
    }

public:
    PeriodicTriangulation3(const Matrix& points,const Matrix& raw_weights,const Matrix& origin,double period)
        : sites_(origin,period)
    {
        if (points.cols()!=3 || points.rows()>(std::numeric_limits<int>::max)()
            || raw_weights.rows()!=points.rows() || raw_weights.cols()!=1)
            throw std::invalid_argument("Expected (N,3) points and N compatible weights");
        std::vector<Point> source;
        source.reserve(points.rows());
        for (Eigen::Index i=0;i<points.rows();++i) {
            const auto p=sites_.point(points,i);
            const auto w=weight(raw_weights(i,0));
            const auto id=sites_.add(p);
            weights_.emplace(id,w);
            source.emplace_back(to_native(p,w));
        }
        if (!source.empty()) tri_.insert(source.begin(),source.end());
    }

    int insert(const Matrix& pos,double raw_weight)
    {
        const auto p=sites_.point(pos);
        const auto w=weight(raw_weight);
        const auto id=sites_.add(p);
        try {
            weights_.emplace(id,w);
            tri_.insert(to_native(p,w));
        } catch (...) {
            weights_.erase(id);
            sites_.erase(id);
            throw;
        }
        return id;
    }

    void remove(int id)
    {
        remove_visible(id,vertex(sites_.get(id)));
        weights_.erase(id);
        sites_.erase(id);
    }

    void move(int id,const Matrix& pos)
    {
        const auto old=sites_.get(id);
        const auto p=sites_.point(pos);
        if (old==p) return;
        sites_.check_new(p);
        const auto h=vertex(old);
        // 插入加权点可能隐藏旧点；先移除以免误用失效句柄。Delaunay 用原生位移。
        if constexpr (Weighted) {
            remove_visible(id,h);
            tri_.insert(to_native(p,weights_.at(id)));
        } else tri_.move_point(h,p);
        sites_.move(id,old,p);
    }

    Eigen::VectorXi hidden_ids() const
    {
        std::set<int> seen;
        for (auto it=tri_.periodic_points_begin(Tri::UNIQUE);it!=tri_.periodic_points_end(Tri::UNIQUE);++it)
            seen.insert(sites_.id(bare((*it).first)));
        Eigen::VectorXi ids(sites_.entries().size()-seen.size());
        Eigen::Index i=0;
        for (const auto& [id,point]:sites_.entries()) {
            (void)point;
            if (!seen.contains(id)) ids(i++)=id;
        }
        return ids;
    }

    auto get_cover() const
    {
        const auto count=tri_.number_of_sheets();
        return std::make_tuple(count[0]*count[1]*count[2],can_use_one_sheet());
    }

    void set_cover(int sheets)
    {
        if (sheets!=1 && sheets!=27) throw std::invalid_argument("Expected 1 or 27 periodic sheets");
        if (tri_.number_of_vertices()==0) throw std::invalid_argument("Cannot convert an empty periodic triangulation");
        if (sheets==1 && !tri_.is_1_cover()) {
            if (!can_use_one_sheet())
                throw std::invalid_argument("Periodic triangulation is not safely representable in one sheet");
            tri_.convert_to_1_sheeted_covering();
        } else if (sheets==27 && tri_.is_1_cover()) tri_.convert_to_27_sheeted_covering();
    }

    bool valid() const { return tri_.is_valid(false,0); }

    std::tuple<Indices,Indices> get_simplices(int dimension,int mode) const
    {
        const auto which=iterator_mode<Tri>(mode);
        switch (dimension) {
        case 0: return collect<1>(tri_.periodic_points_begin(which),tri_.periodic_points_end(which));
        case 1: return collect<2>(tri_.periodic_segments_begin(which),tri_.periodic_segments_end(which));
        case 2: return collect<3>(tri_.periodic_triangles_begin(which),tri_.periodic_triangles_end(which));
        case 3: return collect<4>(tri_.periodic_tetrahedra_begin(which),tri_.periodic_tetrahedra_end(which));
        default: throw std::invalid_argument("Expected periodic simplex dimension 0, 1, 2, or 3");
        }
    }

    auto locate(const Matrix& pos) const
    {
        const auto p=sites_.point(pos);
        typename Tri::Locate_type type=Tri::EMPTY;
        int first=-1,second=-1;
        Offset lo;
        // 返回原生 walk 真正比较几何时采用的查询副本，并非公开 locate 的简化偏移。
        const auto cell=tri_.periodic_locate(to_native(p,K::FT(0)),Offset(),lo,type,first,second);
        PackedSimplices<3,4> packed;
        if (cell!=Cell()) packed.append(tri_.periodic_tetrahedron(cell),point_id());
        auto [ids,off]=packed.finish();
        Indices query_shift(1,3);
        for (int a=0;a<3;++a) query_shift(0,a)=lo[a];
        return std::make_tuple(static_cast<int>(type),type==Tri::CELL || type==Tri::EMPTY?-1:first,
                               type==Tri::EDGE?second:-1,std::move(query_shift),
                               std::move(ids),std::move(off));
    }

    int nearest(const Matrix& pos) const
    {
        const auto p=sites_.point(pos);
        if (tri_.number_of_vertices()==0) return -1;
        if constexpr (Weighted) return sites_.id(bare(tri_.nearest_power_vertex(p,Cell())->point()));
        else return sites_.id(tri_.nearest_vertex(p)->point());
    }

    int sphere_side(const Matrix& pos,double raw_weight,int index,int mode,const Indices& query_offset) const
    {
        if (query_offset.rows()!=1 || query_offset.cols()!=3)
            throw std::invalid_argument("Expected one 3D integer periodic offset");
        const auto it=cell_iterator(index,mode);
        const auto simplex=*it;
        std::array<Point,5> p;
        for (int i=0;i<4;++i) {
            const auto& [point,offset]=simplex[i];
            if constexpr (Weighted) p[i]=W(sites_.lift(bare(point),offset),point.weight());
            else p[i]=sites_.lift(point,offset);
        }
        const Offset shift(query_offset(0,0),query_offset(0,1),query_offset(0,2));
        p[4]=to_native(sites_.lift(sites_.point(pos),shift),weight(raw_weight));
        if constexpr (Weighted)
            return static_cast<int>(K().power_side_of_bounded_power_sphere_3_object()(p[0],p[1],p[2],p[3],p[4]));
        else
            return static_cast<int>(K().side_of_bounded_sphere_3_object()(p[0],p[1],p[2],p[3],p[4]));
    }

    int periodic_sphere_side(const Matrix& pos,double raw_weight,int index,bool stored) const
    {
        const auto it=cell_iterator(index,stored?1:0);
        const auto p=to_native(sites_.point(pos),weight(raw_weight));
        if constexpr (Weighted) return static_cast<int>(tri_.side_of_power_sphere(it.get_cell(),p));
        else return static_cast<int>(tri_.side_of_sphere(it.get_cell(),p));
    }

    Matrix get_dual_points(int mode) const
    {
        const auto which=iterator_mode<Tri>(mode);
        std::vector<P> points;
        for (auto it=tri_.periodic_tetrahedra_begin(which);it!=tri_.periodic_tetrahedra_end(which);++it) {
            const auto cell=it.get_cell();
            // 原生 dual(cell) 是原存储副本的中心；平移至本次枚举所选的副本。
            const auto translate=(*it)[0].second-tri_.periodic_point(cell,0).second;
            points.push_back(sites_.lift(tri_.dual(cell),translate));
        }
        return coordinates(points);
    }

    Matrix get_dual_segments(bool stored) const
    {
        const auto which=stored?Tri::STORED:Tri::UNIQUE;
        std::vector<P> points;
        for (auto it=tri_.periodic_triangles_begin(which);it!=tri_.periodic_triangles_end(which);++it) {
            const auto dual=tri_.dual(*it.get_facet());
            for (const auto& endpoint:dual) points.push_back(tri_.construct_point(endpoint));
        }
        return coordinates(points);
    }

    auto get_dual_lower(int dimension,bool stored) const
    {
        const auto which=stored?Tri::STORED:Tri::UNIQUE;
        std::vector<int> offsets{0};
        std::vector<P> points;
        const auto finish_row=[&]() {
            if (points.size()>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
                throw std::overflow_error("Too many periodic dual vertices");
            offsets.push_back(static_cast<int>(points.size()));
        };
        if (dimension==1) {
            for (auto it=tri_.periodic_segments_begin(which);it!=tri_.periodic_segments_end(which);++it) {
                tri_.dual(*it.get_edge(),std::back_inserter(points));
                finish_row();
            }
        } else if (dimension==0) {
            for (auto it=tri_.periodic_points_begin(which);it!=tri_.periodic_points_end(which);++it) {
                tri_.dual(Vertex(it.get_vertex()),std::back_inserter(points));
                finish_row();
            }
        } else throw std::invalid_argument("Expected periodic dual primal dimension 0 or 1");
        Eigen::VectorXi ends(offsets.size());
        std::copy(offsets.begin(),offsets.end(),ends.data());
        return std::make_tuple(std::move(ends),coordinates(points));
    }
};

template<class State>
void bind_periodic_3(nb::module_& module,const char* name)
{
    nb::class_<State>(module,name)
        .def(nb::init<const Matrix&,const Matrix&,const Matrix&,double>())
        .def("insert",&State::insert)
        .def("remove",&State::remove)
        .def("move",&State::move)
        .def("get_hidden_ids",&State::hidden_ids)
        .def("get_cover",&State::get_cover)
        .def("set_cover",&State::set_cover)
        .def("is_valid",&State::valid)
        .def("get_simplices",&State::get_simplices)
        .def("locate",&State::locate)
        .def("nearest",&State::nearest)
        .def("sphere_side",&State::sphere_side)
        .def("periodic_sphere_side",&State::periodic_sphere_side)
        .def("get_dual_points",&State::get_dual_points)
        .def("get_dual_segments",&State::get_dual_segments)
        .def("get_dual_lower",&State::get_dual_lower);
}
} // namespace periodic
