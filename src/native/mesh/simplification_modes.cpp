// CGAL 原生简化策略。用轻量类型擦除复用折叠循环，避免矩阵策略组合的编译爆炸。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Surface_mesh_simplification/edge_collapse.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Bounded_distance_placement.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Bounded_normal_change_filter.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Constrained_placement.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_count_ratio_stop_predicate.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_count_stop_predicate.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_length_cost.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_length_stop_predicate.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Face_count_ratio_stop_predicate.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Face_count_stop_predicate.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/GarlandHeckbert_plane_and_line_policies.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/GarlandHeckbert_plane_policies.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/GarlandHeckbert_probabilistic_plane_policies.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/GarlandHeckbert_probabilistic_triangle_policies.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/GarlandHeckbert_triangle_policies.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Midpoint_placement.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Polyhedral_envelope_filter.h>
#include <nanobind/stl/array.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iterator>
#include <memory>
#include <optional>

namespace {
using namespace mesh_query;
namespace SMS=CGAL::Surface_mesh_simplification;
namespace PMP=CGAL::Polygon_mesh_processing;
using K=compas::Kernel;
using Point=K::Point_3;
using Vertex=Mesh::Vertex_index;
using VP=boost::property_map<Mesh,CGAL::vertex_point_t>::type;
using Profile=SMS::Edge_profile<Mesh,VP,K>;
using Placement=std::optional<Point>;
using Mask=Mesh::Property_map<Mesh::Edge_index,bool>;
using Result=std::tuple<compas::RowMatrixXd,compas::RowMatrixXi>;
using Parameters=std::array<double,3>;

struct Placement_policy {
    std::function<Placement(const Profile&)> impl;
    Placement operator()(const Profile& profile) const { return impl(profile); }
};

struct Cost_policy {
    using Update_tag=CGAL::Tag_true;
    std::function<std::optional<double>(const Profile&,const Placement&)> eval;
    std::function<void(const Mesh&, const VP&, const K&)> init;
    std::function<void(const Profile&,Vertex)> update;

    std::optional<double> operator()(const Profile& profile,const Placement& p) const {
        if (!p) return std::nullopt;
        auto cost=eval(profile,p);
        if (cost && !std::isfinite(*cost))
            throw std::runtime_error("CGAL simplification generated non-finite cost");
        return cost;
    }
    void initialize(const Mesh& m,const VP& vpm,const K& k) const {
        if (init) init(m,vpm,k);
    }
    void update_after_collapse(const Profile& p,Vertex v) const {
        if (update) update(p,v);
    }
};

struct Collapse_filter {
    std::function<Placement(const Profile&,Placement)> impl;
    Placement operator()(const Profile& profile,Placement p) const {
        return impl(profile,std::move(p));
    }
};

struct Weld_stop {
    std::function<bool(const double&,const Profile&,std::size_t,std::size_t)> impl;
    bool operator()(const double& cost,const Profile& p,std::size_t start,std::size_t current) const {
        return impl(cost,p,start,current);
    }
};

struct Policies {
    Cost_policy cost;
    Placement_policy place;
};

template<class Native>
Policies native_qem(std::shared_ptr<Native> policy)
{
    Cost_policy cost{
        [policy](const Profile& profile,const Placement& p) { return policy->get_cost()(profile,p); },
        [policy](const Mesh& m,const VP& vpm,const K& k) { policy->get_cost().initialize(m,vpm,k); },
        [policy](const Profile& profile,Vertex v) { policy->get_cost().update_after_collapse(profile,v); },
    };
    return {std::move(cost),{[policy](const Profile& profile) { return policy->get_placement()(profile); }}};
}

Policies choose_policies(Mesh& mesh,int method,const Parameters& lt,VRef normals,double line,double discontinuity)
{
    if (method==0) {
        using LTC=SMS::LindstromTurk_cost<Mesh>;
        using LTP=SMS::LindstromTurk_placement<Mesh>;
        const auto p=LTC::LindstromTurk_params(lt[0],lt[1],lt[2]);
        return {{LTC(p),{},{}},{LTP(p)}};
    }
    if (method==1) return {{SMS::Edge_length_cost<Mesh>(),{},{}},{SMS::Midpoint_placement<Mesh>()}};
    if (method==2) return native_qem(std::make_shared<SMS::GarlandHeckbert_plane_policies<Mesh,K>>(mesh));
    if (method==3) return native_qem(std::make_shared<SMS::GarlandHeckbert_probabilistic_plane_policies<Mesh,K>>(mesh));
    if (method==4) return native_qem(std::make_shared<SMS::GarlandHeckbert_triangle_policies<Mesh,K>>(mesh));
    if (method==5) return native_qem(std::make_shared<SMS::GarlandHeckbert_probabilistic_triangle_policies<Mesh,K>>(mesh));

    using P=SMS::GarlandHeckbert_plane_and_line_policies<Mesh,K>;
    const auto np=CGAL::parameters::line_policies_weight(line).discontinuity_multiplier(discontinuity);
    if (!normals.rows()) return native_qem(std::make_shared<P>(mesh,np));
    const auto zero=K::Vector_3(CGAL::NULL_VECTOR);
    auto map=mesh.add_property_map<Vertex,K::Vector_3>("v:simplify_normal",zero).first;
    for (auto vertex:mesh.vertices()) {
        Eigen::Vector3d n=normals.row(vertex.idx()).transpose();
        const double scale=n.cwiseAbs().maxCoeff();
        if (!(scale>0.)) throw std::invalid_argument("Every supplied normal must be nonzero");
        n/=scale;
        n.normalize();
        map[vertex]=K::Vector_3(n.x(),n.y(),n.z());
    }
    return native_qem(std::make_shared<P>(mesh,np.vertex_normal_map(map)));
}

Weld_stop stop_policy(const Mesh& mesh,int mode,double target)
{
    if (mode==0) {
        const auto cap=std::max<std::size_t>(1,static_cast<std::size_t>(std::ceil(target*mesh.number_of_edges())));
        return {{[cap](double,const Profile&,std::size_t,std::size_t current) { return current<=cap; }}};
    }
    if (mode==1) {
        const auto cap=static_cast<std::size_t>(target);
        return {{[cap](double,const Profile& profile,std::size_t,std::size_t) {
            return profile.surface_mesh().number_of_faces()<=cap;
        }}};
    }
    if (mode==2) return {SMS::Edge_count_stop_predicate<Mesh>(static_cast<std::size_t>(target))};
    if (mode==3) return {SMS::Face_count_stop_predicate<Mesh>(static_cast<std::size_t>(target))};
    if (mode==4) return {SMS::Face_count_ratio_stop_predicate<Mesh>(target,mesh)};
    if (mode==5) return {SMS::Edge_length_stop_predicate<double>(target)};
    return {SMS::Edge_count_ratio_stop_predicate<Mesh>(target)};
}

Collapse_filter collapse_filter(int mode,double distance)
{
    using Normal=SMS::Bounded_normal_change_filter<>;
    if (mode==0) return {Normal()};
    if (mode==1) {
        auto p=std::make_shared<SMS::Polyhedral_envelope_filter<K>>(distance);
        return {{[p](const Profile& q,Placement op) { return (*p)(q,std::move(op)); }}};
    }
    auto p=std::make_shared<SMS::Polyhedral_envelope_filter<K,Normal>>(distance,Normal());
    return {{[p](const Profile& q,Placement op) { return (*p)(q,std::move(op)); }}};
}

Placement_policy protect_placement(const Mask& mask,const Placement_policy& place,double distance)
{
    using Locked=SMS::Constrained_placement<Placement_policy,Mask>;
    const Locked fixed(mask,place);
    // 不能用 {fixed}：Locked 继承 Placement_policy，列表初始化会切掉锁边逻辑。
    if (distance==0.) return {[fixed](const Profile& q) { return fixed(q); }};

    // 原生包在首次候选时建立参考曲面 AABB。以共享地址持有，防止缓存浅拷贝。
    auto p=std::make_shared<SMS::Bounded_distance_placement<Locked,K>>(distance,fixed);
    return {{[p](const Profile& q) { return (*p)(q); }}};
}

bool valid_length(double x)
{
    return x>0. && std::isnormal(x*x);
}

Result simplify_modes(VRef v,FRef f,FRef edges,bool preserve_boundary,int stop_mode,double target,
                      int method,const Parameters& lt,VRef normals,double line,double discontinuity,
                      int filter_mode,double envelope,double placement_distance,bool relaxed)
{
    constexpr auto limit=(std::numeric_limits<int>::max)();
    if (stop_mode<0 || stop_mode>6 || method<0 || method>6 || filter_mode<0 || filter_mode>2 ||
        !std::isfinite(target) || target<=0. ||
        ((stop_mode==0 || stop_mode==4 || stop_mode==6) && target>1.) ||
        ((stop_mode==1 || stop_mode==2 || stop_mode==3) && (target>limit || std::floor(target)!=target)) ||
        (stop_mode==5 && !valid_length(target)))
        throw std::invalid_argument("Invalid simplification stop policy or threshold");
    if (edges.cols()!=2 || f.rows()>limit/3 || normals.cols()!=3 ||
        (normals.rows() && (method!=6 || normals.rows()!=v.rows() || !normals.allFinite())))
        throw std::invalid_argument("Expected feature edges and optional plane-and-line normals");
    if (!std::isfinite(line) || line<=0. || !std::isfinite(1./line) ||
        !std::isfinite(discontinuity) || discontinuity<0. ||
        (placement_distance!=0. && !valid_length(placement_distance)) ||
        (filter_mode ? !valid_length(envelope) : envelope!=0.) ||
        !(lt[0]+lt[1]+lt[2]>0.) ||
        std::any_of(lt.begin(),lt.end(),[](double x) { return !std::isfinite(x) || x<0. || x>1.; }))
        throw std::invalid_argument("Invalid simplification weights or geometric tolerances");

    auto mesh=make_query_mesh(v,f);
    if (!mesh.number_of_faces() || !CGAL::is_valid_polygon_mesh(mesh))
        throw std::invalid_argument("Expected a nonempty valid triangle mesh");
    for (auto vertex:mesh.vertices()) {
        if (mesh.is_isolated(vertex)) throw std::invalid_argument("Isolated vertices are not supported");
    }
    std::vector<Mesh::Halfedge_index> singular;
    PMP::non_manifold_vertices(mesh,std::back_inserter(singular));
    if (!singular.empty()) throw std::invalid_argument("Nonmanifold vertices are not supported");
    if (v.cwiseAbs().maxCoeff()>1e12)
        throw std::invalid_argument("Simplification coordinates exceed the supported numeric extent");
    for (auto face:mesh.faces()) {
        const auto h=mesh.halfedge(face);
        if (!std::isnormal(CGAL::squared_area(mesh.point(mesh.source(h)),mesh.point(mesh.target(h)),
                                              mesh.point(mesh.target(mesh.next(h))))))
            throw std::invalid_argument("Simplification requires representable squared triangle areas");
    }

    auto locked=mesh.add_property_map<Mesh::Edge_index,bool>("e:simplify_mode_locked",false).first;
    if (preserve_boundary) for (auto e:mesh.edges()) locked[e]=mesh.is_border(e);
    for (Eigen::Index i=0;i<edges.rows();++i) {
        const int a=edges(i,0),b=edges(i,1);
        if (a<0 || b<0 || a>=v.rows() || b>=v.rows() || a==b)
            throw std::invalid_argument("Invalid feature edge indices");
        const auto h=mesh.halfedge(Vertex(a),Vertex(b));
        if (!h.is_valid()) throw std::invalid_argument("Feature edge is not in the input mesh");
        locked[mesh.edge(h)]=true;
    }

    // CGAL 保证锁边不被收缩；同时验证每条边的物理端点仍是原输入点。
    std::vector<std::tuple<Mesh::Edge_index,Point,Point>> protected_geometry;
    for (auto e:mesh.edges()) if (locked[e]) {
        const auto h=mesh.halfedge(e);
        protected_geometry.emplace_back(e,mesh.point(mesh.source(h)),mesh.point(mesh.target(h)));
    }

    const auto strategy=choose_policies(mesh,method,lt,normals,line,discontinuity);
    const auto bound_geometry=collapse_filter(filter_mode,envelope);
    const auto place=protect_placement(locked,strategy.place,placement_distance);
    const auto stop=stop_policy(mesh,stop_mode,target);
    const auto params=CGAL::parameters::edge_is_constrained_map(locked).get_cost(strategy.cost)
                                     .get_placement(place).filter(bound_geometry);
    if (relaxed) SMS::edge_collapse(mesh,stop,params.use_relaxed_order(CGAL::Tag_true()));
    else SMS::edge_collapse(mesh,stop,params);

    if (!mesh.number_of_faces() || !CGAL::is_valid_polygon_mesh(mesh))
        throw std::runtime_error("Simplification produced an invalid triangle mesh");
    for (const auto& [e,a,b]:protected_geometry) {
        if (mesh.is_removed(e))
            throw std::runtime_error("Simplification removed a protected edge");
        const auto h=mesh.halfedge(e);
        const auto& p=mesh.point(mesh.source(h));
        const auto& q=mesh.point(mesh.target(h));
        if (!((p==a && q==b) || (p==b && q==a)))
            throw std::runtime_error("Simplification moved a protected edge endpoint");
    }
    for (auto face:mesh.faces()) {
        const auto h=mesh.halfedge(face);
        if (CGAL::collinear(mesh.point(mesh.source(h)),mesh.point(mesh.target(h)),mesh.point(mesh.target(mesh.next(h)))))
            throw std::runtime_error("Simplification produced a degenerate triangle");
    }
    mesh.collect_garbage();
    auto result=compas::mesh_to_vertices_and_faces(mesh);
    if (!std::get<0>(result).allFinite()) throw std::runtime_error("Simplification returned non-finite vertices");
    return result;
}
}

void bind_simplification_modes(nb::module_& m)
{
    m.def("simplify_modes",&simplify_modes,nb::call_guard<nb::gil_scoped_release>());
}
