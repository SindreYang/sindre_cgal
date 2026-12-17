// CGAL 四面体等向重网格：使用原单元和材料标签。
#include "compas.h"
#include <CGAL/Adaptive_remeshing_sizing_field.h>
#include <CGAL/Cartesian_converter.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/intersections.h>
#include <boost/property_map/property_map.hpp>
#include <CGAL/SMDS_3/tet_soup_to_c3t3.h>
#include <CGAL/Tetrahedral_remeshing/Remeshing_triangulation_3.h>
#include <CGAL/tetrahedral_remeshing.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <tuple>
#include <variant>

namespace {
using Remesh_base_kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Exact_ray_kernel = CGAL::Simple_cartesian<CGAL::Exact_rational>;

// AABB 投影会将射线平移到三角形顶点再判断是否平行；EPICK 对两个
// 原点分别舍入时可能误入要求严格共面的相交分支。只在该基元对上
// 精确求交，求得交点后再舍入，其他重网格运算仍使用原来的 EPICK。
struct K : Remesh_base_kernel {
    struct Construct_ray_3 : Remesh_base_kernel::Construct_ray_3 {
        using Remesh_base_kernel::Construct_ray_3::operator();

        Remesh_base_kernel::Ray_3 operator()(const Remesh_base_kernel::Point_3& p,const Remesh_base_kernel::Vector_3& d) const {
            const Remesh_base_kernel::Construct_ray_3 construct;
            const auto ray=construct(p,d);
            if (!ray.is_degenerate() || d==CGAL::NULL_VECTOR) return ray;

            // CGAL 的 EPICK 射线用两个点保存。若 p+d 舍入回 p，则
            // 用二的整数次幂放大 d，只改变参数尺度，不改变射线方向。
            const double components[]{d.x(),d.y(),d.z()};
            const double source[]{p.x(),p.y(),p.z()};
            int axis=0;
            for (int k=1;k<3;++k)
                if (std::abs(components[k])>std::abs(components[axis])) axis=k;
            const int shift=(std::max)(1,(source[axis] == 0 ? std::ilogb(std::abs(components[axis])) : std::ilogb(std::abs(source[axis])))-
                                           std::ilogb(std::abs(components[axis]))-48);
            const Remesh_base_kernel::Vector_3 enlarged(std::scalbn(components[0],shift),
                                    std::scalbn(components[1],shift),
                                    std::scalbn(components[2],shift));
            return construct(p,enlarged);
        }
    };

    struct Construct_opposite_ray_3 : Remesh_base_kernel::Construct_opposite_ray_3 {
        using Remesh_base_kernel::Construct_opposite_ray_3::operator();
        Remesh_base_kernel::Ray_3 operator()(const Remesh_base_kernel::Ray_3& ray) const {
            return Construct_ray_3()(ray.source(),-ray.to_vector());
        }
    };
    Construct_ray_3 construct_ray_3_object() const { return {}; }
    Construct_opposite_ray_3 construct_opposite_ray_3_object() const { return {}; }

    struct Do_intersect_3 : Remesh_base_kernel::Do_intersect_3 {
        using Remesh_base_kernel::Do_intersect_3::operator();
        bool operator()(const Remesh_base_kernel::Ray_3& ray,const Remesh_base_kernel::Triangle_3& triangle) const {
            const CGAL::Cartesian_converter<Remesh_base_kernel,Exact_ray_kernel> exact;
            const auto r=exact(ray);
            const auto t=exact(triangle);
            // 零法向没有可用的投影射线；不向 AABB 返回需除以零的交点。
            return !r.is_degenerate() && CGAL::do_intersect(r,t);
        }
        bool operator()(const Remesh_base_kernel::Triangle_3& triangle,const Remesh_base_kernel::Ray_3& ray) const {
            return (*this)(ray,triangle);
        }
    };

    struct Intersect_3 : Remesh_base_kernel::Intersect_3 {
        using Remesh_base_kernel::Intersect_3::operator();
        using Result = CGAL::Intersection_traits<Remesh_base_kernel,Remesh_base_kernel::Ray_3,Remesh_base_kernel::Triangle_3>::result_type;
        Result operator()(const Remesh_base_kernel::Ray_3& ray,const Remesh_base_kernel::Triangle_3& triangle) const {
            const CGAL::Cartesian_converter<Remesh_base_kernel,Exact_ray_kernel> exact;
            const CGAL::Cartesian_converter<Exact_ray_kernel,Remesh_base_kernel> rounded;
            const auto r=exact(ray);
            const auto t=exact(triangle);
            if (r.is_degenerate()) return std::nullopt;
            const auto hit=CGAL::intersection(r,t);
            if (!hit) return std::nullopt;
            if (const auto* p=std::get_if<Exact_ray_kernel::Point_3>(&*hit)) return rounded(*p);
            return rounded(std::get<Exact_ray_kernel::Segment_3>(*hit));
        }
        Result operator()(const Remesh_base_kernel::Triangle_3& triangle,const Remesh_base_kernel::Ray_3& ray) const {
            return (*this)(ray,triangle);
        }
    };

    Do_intersect_3 do_intersect_3_object() const { return {}; }
    Intersect_3 intersect_3_object() const { return {}; }
};
using Tr = CGAL::Tetrahedral_remeshing::Remeshing_triangulation_3<K>;
using V = compas::RowMatrixXd;
using I = compas::RowMatrixXi;
using Point = K::Point_3;
using Tet = std::array<int,4>;
using Face = std::array<int,3>;
using Edge = std::array<int,2>;
struct Incident {
    int a=-1, b=-1;
    CGAL::Orientation side=CGAL::COPLANAR;
};
using Facets = std::map<Face,Incident>;
using Vh = Tr::Vertex_handle;
using Ch = Tr::Cell_handle;
using Native_sizing = CGAL::Adaptive_remeshing_sizing_field<Tr>;

template <std::size_t N, typename T>
std::array<T,N> ordered(std::array<T,N> values) {
    std::sort(values.begin(),values.end());
    return values;
}

template <std::size_t N>
std::array<int,N> constraint(const I& rows,Eigen::Index i,Eigen::Index nv) {
    std::array<int,N> ids;
    for (std::size_t j=0;j<N;++j) ids[j]=rows(i,j);
    ids=ordered(ids);
    if (ids.front()<0 || ids.back()>=nv || std::adjacent_find(ids.begin(),ids.end())!=ids.end())
        throw std::invalid_argument("Invalid tetrahedral constraint vertex indices");
    return ids;
}

template <std::size_t N>
std::array<Point,N> geometry_key(const std::vector<Point>& points,const std::array<int,N>& ids) {
    std::array<Point,N> key;
    for (std::size_t i=0;i<N;++i) key[i]=points[ids[i]];
    return ordered(key);
}

[[noreturn]] void invalid(bool output, const char* reason) {
    if (output) throw std::runtime_error(reason);
    throw std::invalid_argument(reason);
}

// 检查每个顶点/边周围的四面体是否经由包含它的面连通。
struct Star {
    std::map<int,int> parent;
    int count=0;
    void add(int c) { parent.emplace(c,c); ++count; }
    int root(int a) {
        while (parent.at(a)!=a) {
            parent.at(a)=parent.at(parent.at(a));
            a=parent.at(a);
        }
        return a;
    }
    void join(int a,int b) {
        a=root(a); b=root(b);
        if (a!=b) { parent.at(a)=b; --count; }
    }
};

Facets validate(const std::vector<Point>& p,std::vector<Tet>& cells,bool output) {
    for (const auto& q:p)
        if (!std::isfinite(q.x()) || !std::isfinite(q.y()) || !std::isfinite(q.z()))
            invalid(output,"Nonfinite tetrahedral vertex");
    if (std::set<Point>(p.begin(),p.end()).size()!=p.size())
        invalid(output,"Coincident vertices require a common index");

    Facets faces;
    std::set<Tet> distinct;
    std::vector<Star> vertex_stars(p.size());
    std::map<Edge,Star> edge_stars;
    for (int c=0;c<static_cast<int>(cells.size());++c) {
        auto& t=cells[c];
        auto k=t;
        std::sort(k.begin(),k.end());
        if (k[0]<0 || static_cast<std::size_t>(k[3])>=p.size()
            || std::adjacent_find(k.begin(),k.end())!=k.end())
            invalid(output,"Invalid tetrahedral vertex index");
        if (!distinct.insert(k).second) invalid(output,"Duplicate tetrahedral cell");
        const auto sign=CGAL::orientation(p[t[0]],p[t[1]],p[t[2]],p[t[3]]);
        if (sign==CGAL::COPLANAR || (output && sign!=CGAL::POSITIVE))
            invalid(output,"Degenerate or inverted tetrahedron");
        if (sign==CGAL::NEGATIVE) std::swap(t[0],t[1]);
        for (int i=0;i<4;++i) {
            vertex_stars[k[i]].add(c);
            for (int j=i+1;j<4;++j) edge_stars[{k[i],k[j]}].add(c);
            Face f{t[(i+1)%4],t[(i+2)%4],t[(i+3)%4]};
            std::sort(f.begin(),f.end());
            const auto side=CGAL::orientation(p[f[0]],p[f[1]],p[f[2]],p[t[i]]);
            auto& entry=faces[f];
            if (entry.a==-1) entry={c,-1,side};
            else {
                if (entry.b!=-1) invalid(output,"Nonmanifold tetrahedral facet");
                if (entry.side==side) invalid(output,"Adjacent tetrahedra overlap across a facet");
                entry.b=c;
            }
        }
    }
    std::map<Edge,int> boundary_edges;
    for (const auto& [f,q]:faces) {
        for (int i=0;i<3;++i) {
            Edge e{f[i],f[(i+1)%3]};
            if (e[0]>e[1]) std::swap(e[0],e[1]);
            if (q.b==-1) ++boundary_edges[e];
            else {
                vertex_stars[f[i]].join(q.a,q.b);
                edge_stars.at(e).join(q.a,q.b);
            }
        }
    }
    for (const auto& [e,count]:boundary_edges)
        if (count!=2) invalid(output,"Nonmanifold tetrahedral boundary edge");
    for (const auto& s:vertex_stars)
        if (s.count!=1) invalid(output,"Unused vertex or disconnected tetrahedral vertex neighborhood");
    for (const auto& [e,s]:edge_stars)
        if (s.count!=1) invalid(output,"Disconnected tetrahedral edge neighborhood");
    return faces;
}

using SurfaceKey=std::tuple<std::array<Point,3>,int,int>;
std::set<SurfaceKey> boundary_keys(const std::vector<Point>& p,const std::vector<int>& labels,const Facets& faces) {
    std::set<SurfaceKey> keys;
    for (const auto& [f,q]:faces) {
        const int a=labels[q.a],b=q.b==-1?0:labels[q.b];
        if (a==b) continue;
        std::array<Point,3> pts{p[f[0]],p[f[1]],p[f[2]]};
        std::sort(pts.begin(),pts.end());
        keys.emplace(pts,(std::min)(a,b),(std::max)(a,b));
    }
    return keys;
}

// 交界线的材料拓扑由 CGAL 自动标记；同一材料对的几何折线需显式标记，
// 否则光顺可能将两个面的三角片跨线重连。45° 阈值避免锁死普通曲面网格。
struct Sharp_edge_map {
    using key_type=std::pair<Tr::Vertex_handle,Tr::Vertex_handle>;
    using value_type=bool;
    using reference=bool;
    using category=boost::read_write_property_map_tag;
    std::set<key_type>* edges;

    friend bool get(const Sharp_edge_map& map,const key_type& key) {
        return map.edges && map.edges->count(key)!=0;
    }
    friend void put(const Sharp_edge_map& map,const key_type& key,bool value) {
        if (value) map.edges->insert(key);
        else map.edges->erase(key);
    }
};

// 共享句柄集合由原生原子操作更新：单元删除前移除，新单元继承选区。
// 默认仍按非零域编号选择全部单元，与 CGAL 的默认选择器一致。
struct Selected_cells_map {
    using key_type=Ch;
    using value_type=bool;
    using reference=bool;
    using category=boost::read_write_property_map_tag;
    std::set<Ch>* cells=nullptr;

    friend bool get(const Selected_cells_map& map,const Ch& cell) {
        return map.cells ? map.cells->contains(cell) : cell->subdomain_index()!=0;
    }
    friend void put(const Selected_cells_map& map,const Ch& cell,bool value) {
        if (!map.cells) return;
        if (value) map.cells->insert(cell);
        else map.cells->erase(cell);
    }
};

// 原生只需读入面约束。以三个顶点句柄记键，两侧单元给出同一标记。
struct Constrained_facets_map {
    using key_type=Tr::Facet;
    using value_type=bool;
    using reference=bool;
    using category=boost::readable_property_map_tag;
    const std::set<std::array<Vh,3>>* facets=nullptr;

    friend bool get(const Constrained_facets_map& map,const key_type& f) {
        if (!map.facets || map.facets->empty()) return false;
        const auto& [cell,index]=f;
        return map.facets->contains(ordered(std::array{
            cell->vertex((index+1)%4),cell->vertex((index+2)%4),cell->vertex((index+3)%4)}));
    }
};

struct Remesh_sizing {
    double target;
    const Native_sizing* native;
    nb::handle callback;
    const Eigen::RowVector3d& origin;

    double operator()(const Point& point,int dimension,const Tr::Vertex::Index& index) const {
        if (!native && !callback.is_valid()) return target;
        double size;
        if (native) {
            size=(*native)(point,dimension,index);
        } else {
            nb::gil_scoped_acquire acquire;
            const auto result=callback(nb::make_tuple(point.x()+origin[0],point.y()+origin[1],
                                                      point.z()+origin[2]),dimension,std::get<int>(index));
            if (PyBool_Check(result.ptr()))
                throw std::invalid_argument("Expected a positive numeric tetrahedral sizing value");
            size=nb::cast<double>(result);
        }
        if (!std::isfinite(size) || size<=0 || !std::isfinite(size*size) || size*size==0)
            throw std::invalid_argument("Expected a positive representable tetrahedral sizing value");
        return size;
    }
};

struct Fixed_vertex_map {
    using key_type=Tr::Vertex_handle;
    using value_type=bool;
    using reference=bool;
    using category=boost::readable_property_map_tag;
    const std::set<key_type>* vertices;

    friend bool get(const Fixed_vertex_map& map,const key_type& key) {
        return map.vertices->count(key)!=0;
    }
};

std::set<Sharp_edge_map::key_type> sharp_edges(
      const std::vector<Point>& points,const std::vector<int>& materials,
      const Facets& faces,const std::vector<Tr::Vertex_handle>& handles)
{
    using Exact=Exact_ray_kernel;
    using Material_pair=std::pair<int,int>;
    struct Surface { Exact::Vector_3 normal; Material_pair materials; };
    const CGAL::Cartesian_converter<Remesh_base_kernel,Exact> exact;
    std::vector<Surface> surface;
    std::map<Edge,std::vector<std::size_t>> edge_faces;
    for (const auto& [f,q]:faces) {
        const int a=materials[q.a], b=q.b<0 ? 0 : materials[q.b];
        if (a==b) continue;
        const auto p0=exact(points[f[0]]), p1=exact(points[f[1]]), p2=exact(points[f[2]]);
        auto n=CGAL::cross_product(p1-p0,p2-p0);
        const bool original_owner=(b==0 || a<b);
        if ((q.side==CGAL::POSITIVE)==original_owner) n=-n;
        for (int i=0;i<3;++i) {
            Edge e{f[i],f[(i+1)%3]};
            if (e[1]<e[0]) std::swap(e[0],e[1]);
            edge_faces[e].push_back(surface.size());
        }
        surface.push_back({n,{(std::min)(a,b),(std::max)(a,b)}});
    }
    std::set<Sharp_edge_map::key_type> out;
    for (const auto& [e,adjacent]:edge_faces) {
        if (adjacent.size()!=2) continue;
        const auto& a=surface[adjacent[0]];
        const auto& b=surface[adjacent[1]];
        if (a.materials!=b.materials) continue;
        const Exact::FT dot=a.normal*b.normal;
        if (dot>0 && 2*dot*dot>a.normal.squared_length()*b.normal.squared_length()) continue;
        // 三角剖分导入器在槽位 0 保存无限顶点。
        auto x=handles[e[0]+1], y=handles[e[1]+1];
        if (y<x) std::swap(x,y);
        out.emplace(x,y);
    }
    return out;
}

std::tuple<V,I,Eigen::VectorXi> remesh(const V& v,const I& t,const Eigen::VectorXi& labels,
        double target,int iterations,bool remesh_boundaries,const Eigen::VectorXi& fixed_vertex_indices,
        const Eigen::VectorXi& selected_cell_indices,const I& constrained_facets,const I& constrained_edges,
        bool smooth_constrained_edges,nb::handle sizing_field,bool sizing_from_mesh) {
    const nb::handle callback=sizing_field.is_none() ? nb::handle{} : sizing_field;
    if (callback.is_valid() && !PyCallable_Check(callback.ptr()))
        throw std::invalid_argument("Expected a callable tetrahedral sizing field");
    if (callback.is_valid() && sizing_from_mesh)
        throw std::invalid_argument("Choose either a custom or mesh-derived tetrahedral sizing field");
    nb::gil_scoped_release release;
    const auto limit=(std::numeric_limits<int>::max)();
    if (v.cols()!=3 || v.rows()<4 || v.rows()>limit || !v.allFinite() || t.cols()!=4
        || t.rows()<1 || t.rows()>limit || labels.size()!=t.rows() || (labels.array()<=0).any())
        throw std::invalid_argument("Expected finite Nx3 vertices, Mx4 tetrahedra and M positive labels");
    if (iterations<1 || (!sizing_from_mesh && !callback.is_valid() &&
           (!std::isfinite(target) || target<=0 || !std::isfinite(target*target) || target*target==0)))
        throw std::invalid_argument("Expected positive representable target length and iteration count");
    if (constrained_facets.cols()!=3 || constrained_edges.cols()!=2)
        throw std::invalid_argument("Expected Nx3 constrained facets and Mx2 constrained edges");
    for (int j=0;j<3;++j) {
        const double span=v.col(j).maxCoeff()-v.col(j).minCoeff();
        if (!std::isfinite(span*span)) throw std::invalid_argument("Tetrahedral coordinate extent is too large");
    }
    std::vector<Point> p;
    std::vector<Tet> cells;
    const std::vector<int> materials(labels.data(),labels.data()+labels.size());
    p.reserve(v.rows()); cells.reserve(t.rows());
    for (Eigen::Index i=0;i<v.rows();++i) p.emplace_back(v(i,0),v(i,1),v(i,2));
    for (Eigen::Index i=0;i<t.rows();++i) cells.push_back({t(i,0),t(i,1),t(i,2),t(i,3)});
    const auto before=validate(p,cells,false);

    // 仅对可移动边界启用局部坐标。同行同号且相差至多两倍时，
    // 按 Sterbenz 引理减去偏移不会舍入，从而保留姿态和用户长度单位。
    Eigen::RowVector3d origin=Eigen::RowVector3d::Zero();
    if (remesh_boundaries) {
        for (int j=0;j<3;++j) {
            const double lo=v.col(j).minCoeff(), hi=v.col(j).maxCoeff();
            if (lo>0 && hi/2<=lo) origin[j]=lo;
            if (hi<0 && hi<=lo/2) origin[j]=hi;
        }
        if ((origin.array()!=0).any())
            for (auto& q:p) q=Point(q.x()-origin[0],q.y()-origin[1],q.z()-origin[2]);
    }

    // 从原单元连接关系构造，不重新 Delaunay 剖分。
    Tr mesh;
    std::vector<Tr::Vertex_handle> handles;
    if (!CGAL::SMDS_3::build_triangulation_impl(
            mesh,p,cells,materials,std::map<Face,int>{},handles,false,false,false))
        throw std::invalid_argument("CGAL could not build a conforming tetrahedral mesh");
    // 用输入行映射原生句柄，不能依赖重网格后输出的顶点编号。
    std::set<Tr::Vertex_handle> fixed_vertices;
    std::set<Point> fixed_positions;
    for (Eigen::Index i=0;i<fixed_vertex_indices.size();++i) {
        const int id=fixed_vertex_indices[i];
        if (id<0 || id>=v.rows()) throw std::invalid_argument("Fixed tetrahedral vertex index out of range");
        fixed_vertices.insert(handles[id+1]);
        fixed_positions.emplace(v(id,0),v(id,1),v(id,2));
    }
    // 输入单元行号只用于初始选择；重网格期间由 CGAL 通过可写映射传递。
    std::set<Ch> selected;
    std::vector<bool> selected_rows;
    if (selected_cell_indices.size()) {
        selected_rows.resize(cells.size(),false);
        for (const auto id:selected_cell_indices) {
            if (id<0 || id>=t.rows()) throw std::invalid_argument("Selected tetrahedral cell index out of range");
            if (selected_rows[id]) continue;
            const auto& c=cells[id];
            Ch ch;
            if (!mesh.is_cell(handles[c[0]+1],handles[c[1]+1],handles[c[2]+1],handles[c[3]+1],ch))
                throw std::runtime_error("A selected input cell is missing from the CGAL triangulation");
            selected.insert(ch);
            selected_rows[id]=true;
        }
    }
    const Selected_cells_map cell_map{selected_rows.empty() ? nullptr : &selected};

    // 合并自动折线和显式约束，原生重划可在分裂或折叠时更新折线集合。
    auto features=remesh_boundaries ? sharp_edges(p,materials,before,handles)
                                    : std::set<Sharp_edge_map::key_type>{};
    std::set<std::array<Point,2>> frozen_edges;
    for (Eigen::Index i=0;i<constrained_edges.rows();++i) {
        const auto e=constraint<2>(constrained_edges,i,v.rows());
        auto a=handles[e[0]+1], b=handles[e[1]+1];
        Ch ch; int x,y;
        if (!mesh.is_edge(a,b,ch,x,y)) throw std::invalid_argument("Constrained edge is not an input tetrahedral edge");
        if (b<a) std::swap(a,b);
        features.emplace(a,b);
        if (!remesh_boundaries) frozen_edges.insert(geometry_key(p,e));
    }
    std::set<std::array<Vh,3>> facets;
    std::set<std::array<Point,3>> frozen_facets;
    for (Eigen::Index i=0;i<constrained_facets.rows();++i) {
        const auto f=constraint<3>(constrained_facets,i,v.rows());
        const auto found=before.find(f);
        if (found==before.end()) throw std::invalid_argument("Constrained facet is not an input tetrahedral facet");
        const auto& incidence=found->second;
        const int a=materials[incidence.a], b=incidence.b<0 ? 0 : materials[incidence.b];
        // 6.2.1 原生整数面片编号编码；不让新增内部面约束引发整数溢出。
        if (1000LL*(std::min)(a,b)+(std::max)(a,b)>limit)
            throw std::invalid_argument("Material labels exceed the native constrained-facet patch index range");
        facets.insert(ordered(std::array{handles[f[0]+1],handles[f[1]+1],handles[f[2]+1]}));
        if (!remesh_boundaries) frozen_facets.insert(geometry_key(p,f));
    }
    std::set<std::pair<std::array<Point,4>,int>> frozen_cell_geometry;
    if (!remesh_boundaries && !selected_rows.empty()) {
        for (std::size_t i=0;i<cells.size();++i)
            if (!selected_rows[i]) frozen_cell_geometry.emplace(geometry_key(p,cells[i]),materials[i]);
    }

    const Sharp_edge_map edge_map{&features};
    const auto np=CGAL::parameters::number_of_iterations(iterations)
        .remesh_boundaries(remesh_boundaries).edge_is_constrained_map(edge_map)
        .vertex_is_constrained_map(Fixed_vertex_map{&fixed_vertices})
        .facet_is_constrained_map(Constrained_facets_map{&facets})
        .cell_is_selected_map(cell_map).smooth_constrained_edges(smooth_constrained_edges);
    std::unique_ptr<Native_sizing> derived;
    if (sizing_from_mesh) {
        // 四面体导入器把各有限顶点标成三维。构建尺寸场前先补上真实
        // 表面及选择分界的维度，避免把界面采样误当体内，或触发原生前置条件。
        auto sampling_facets=facets;
        for (const auto& [face,incidence]:before) {
            const auto [a,b,side]=incidence;
            const auto f=ordered(std::array{handles[face[0]+1],handles[face[1]+1],handles[face[2]+1]});
            if (b<0 || materials[a]!=materials[b] ||
                (!selected_rows.empty() && selected_rows[a]!=selected_rows[b]) || facets.contains(f)) {
                sampling_facets.insert(f);
                for (auto vertex:f) vertex->set_dimension(2);
            }
        }
        for (const auto& [a,b]:features) { a->set_dimension(1); b->set_dimension(1); }
        for (auto vertex:fixed_vertices) vertex->set_dimension(0);
        // CGAL 的尺寸场持有 KD 树；C++17 同型纯右值直接构造，不要求移动 KD 树。
        derived.reset(new Native_sizing(CGAL::create_adaptive_remeshing_sizing_field(mesh,
            CGAL::parameters::edge_is_constrained_map(edge_map)
                .facet_is_constrained_map(Constrained_facets_map{&sampling_facets})
                .cell_is_selected_map(cell_map))));
    }
    const Remesh_sizing sizing{target,derived.get(),callback,origin};
    CGAL::tetrahedral_isotropic_remeshing(mesh,sizing,np);

    std::vector<Point> out_p;
    std::vector<Tet> out_cells;
    std::vector<int> out_material;
    std::map<Tr::Vertex_handle,int> ids;
    for (auto ci=mesh.finite_cells_begin();ci!=mesh.finite_cells_end();++ci) {
        if (ci->subdomain_index()<=0 || out_cells.size()>=static_cast<std::size_t>(limit))
            throw std::runtime_error("CGAL produced an invalid volume cell label or too many cells");
        Tet cell;
        for (int j=0;j<4;++j) {
            if (out_p.size()>=static_cast<std::size_t>(limit))
                throw std::overflow_error("Too many tetrahedral vertices for int32 indices");
            const auto vj=ci->vertex(j);
            const auto [it,inserted]=ids.emplace(vj,static_cast<int>(out_p.size()));
            if (inserted) {
                const auto& q=vj->point();
                out_p.emplace_back(q.x()+origin[0],q.y()+origin[1],q.z()+origin[2]);
                if (!fixed_positions.empty()) fixed_positions.erase(out_p.back());
            }
            cell[j]=it->second;
        }
        out_cells.push_back(cell);
        out_material.push_back(ci->subdomain_index());
    }
    if (!fixed_positions.empty())
        throw std::runtime_error("CGAL did not preserve every fixed tetrahedral vertex");
    if (std::set<int>(out_material.begin(),out_material.end())!=std::set<int>(materials.begin(),materials.end()))
        throw std::runtime_error("CGAL changed the set of material labels");
    const auto after=validate(out_p,out_cells,true);
    if (!remesh_boundaries && boundary_keys(p,materials,before)!=boundary_keys(out_p,out_material,after))
        throw std::runtime_error("CGAL changed the protected volume boundary or material interface");
    if (!frozen_facets.empty())
        for (const auto& [f,incidence]:after) frozen_facets.erase(geometry_key(out_p,f));
    for (std::size_t i=0;i<out_cells.size() && (!frozen_edges.empty() || !frozen_cell_geometry.empty());++i) {
        const auto& c=out_cells[i];
        if (!frozen_edges.empty())
            for (int a=0;a<4;++a)
                for (int b=a+1;b<4;++b)
                    frozen_edges.erase(geometry_key(out_p,Edge{c[a],c[b]}));
        if (!frozen_cell_geometry.empty())
            frozen_cell_geometry.erase({geometry_key(out_p,c),out_material[i]});
    }
    if (!frozen_facets.empty() || !frozen_edges.empty() || !frozen_cell_geometry.empty())
        throw std::runtime_error("CGAL changed a frozen explicit constraint or unselected cell");
    V ov(out_p.size(),3);
    I ot(out_cells.size(),4);
    Eigen::VectorXi om(out_material.size());
    for (std::size_t i=0;i<out_p.size();++i) ov.row(i)<<out_p[i].x(),out_p[i].y(),out_p[i].z();
    for (std::size_t i=0;i<out_cells.size();++i) {
        for (int j=0;j<4;++j) ot(i,j)=out_cells[i][j];
        om(i)=out_material[i];
    }
    return {std::move(ov),std::move(ot),std::move(om)};
}
}

NB_MODULE(_tetrahedral_remeshing,m) {
    m.def("remesh",&remesh,"vertices"_a,"tetrahedra"_a,"labels"_a,
          "target_edge_length"_a,"iterations"_a,"remesh_boundaries"_a,"fixed_vertex_indices"_a,
          "selected_cell_indices"_a,"constrained_facets"_a,"constrained_edges"_a,
          "smooth_constrained_edges"_a,"sizing_field"_a.none(),"sizing_from_mesh"_a);
}
