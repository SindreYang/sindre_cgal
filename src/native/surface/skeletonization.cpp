// CGAL 原生骨架提取，校验封闭流形前置条件并保留单节点结果。
#include "skeletonization.h"
#include "checked_mesh_query.h"

#include <CGAL/Mean_curvature_flow_skeletonization.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/boost/graph/helpers.h>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <mutex>
#include <set>
#include <vector>

namespace PMP = CGAL::Polygon_mesh_processing;
using Skeletonization = CGAL::Mean_curvature_flow_skeletonization<compas::Mesh>;

namespace {
using Mesh=compas::Mesh;
constexpr auto index_limit=(std::numeric_limits<int>::max)();

void check_stopping(int max_iterations,double area_variation_factor)
{
    if (max_iterations < 1 || max_iterations > 10000) {
        throw std::invalid_argument("max_iterations must be between 1 and 10000");
    }
    if (!std::isfinite(area_variation_factor) || area_variation_factor < 0.0 ||
        area_variation_factor > 1.0) {
        throw std::invalid_argument("area_variation_factor must be finite and between 0 and 1");
    }
}

Mesh checked_skeleton_mesh(mesh_query::VRef vertices,mesh_query::FRef faces) {
    if (vertices.rows()>index_limit/3)
        throw std::invalid_argument("Skeletonization input exceeds native solver row capacity");
    auto mesh = mesh_query::make_query_mesh(vertices, faces);
    if (mesh.number_of_faces() == 0 || !CGAL::is_closed(mesh)) {
        throw std::invalid_argument("Skeletonization requires a nonempty closed mesh");
    }
    for (auto v : mesh.vertices()) {
        if (mesh.is_isolated(v)) {
            throw std::invalid_argument("Skeletonization does not support isolated vertices");
        }
    }
    if (!CGAL::is_valid_polygon_mesh(mesh)) {
        throw std::invalid_argument("Skeletonization requires a valid triangle mesh");
    }
    std::vector<compas::Mesh::Halfedge_index> non_manifold;
    PMP::non_manifold_vertices(mesh, std::back_inserter(non_manifold));
    if (!non_manifold.empty()) {
        throw std::invalid_argument("Skeletonization requires a manifold mesh");
    }
    auto face_components = mesh.add_property_map<compas::Mesh::Face_index, std::size_t>("f:component", 0).first;
    if (PMP::connected_components(mesh, face_components) != 1) {
        throw std::invalid_argument("Skeletonization requires one connected component");
    }
    return mesh;
}

SkeletonGraph export_graph(const Skeletonization::Skeleton& skeleton,Eigen::Index input_count) {
    const auto node_count = boost::num_vertices(skeleton);
    const auto edge_count = boost::num_edges(skeleton);
    const auto limit = static_cast<std::size_t>((std::numeric_limits<int>::max)());
    if (node_count == 0 || node_count >= limit || edge_count > limit) {
        throw std::runtime_error("Skeleton graph is empty or exceeds the index limit");
    }

    // CGAL 的 vecS 顶点描述符可直接用作骨架点的行索引。
    compas::RowMatrixXd nodes(node_count, 3);
    compas::RowMatrixXi edges(edge_count, 2);
    Eigen::VectorXi offsets(node_count + 1), source_ids(input_count);
    std::vector<bool> seen(input_count, false);
    Eigen::Index cursor = 0;
    offsets[0] = 0;
    for (std::size_t i = 0; i < node_count; ++i) {
        const auto& node = skeleton[i];
        nodes.row(i) << node.point.x(), node.point.y(), node.point.z();
        for (auto v : node.vertices) {
            const std::size_t index = v.idx();
            if (index >= seen.size() || seen[index]) {
                throw std::runtime_error("Invalid skeleton source vertex mapping");
            }
            seen[index] = true;
            source_ids[cursor++] = static_cast<int>(index);
        }
        offsets[i + 1] = static_cast<int>(cursor);
    }
    if (!nodes.allFinite() || cursor != input_count) {
        throw std::runtime_error("Incomplete or nonfinite skeleton graph");
    }
    Eigen::Index i = 0;
    for (auto edge : CGAL::make_range(boost::edges(skeleton))) {
        edges.row(i++) << static_cast<int>(boost::source(edge, skeleton)),
                          static_cast<int>(boost::target(edge, skeleton));
    }
    return {std::move(nodes), std::move(edges), std::move(offsets), std::move(source_ids)};
}

class Staged_skeletonization {
    Mesh input_;
    Skeletonization mcs_;
    std::mutex mutex_;
    bool geometry_done_=false;
    bool topology_started_=false;
    bool pinned_=false;
    bool usable_=true;

    std::unique_lock<std::mutex> acquire() {
        std::unique_lock lock(mutex_,std::try_to_lock);
        if (!lock.owns_lock()) throw std::runtime_error("Skeletonization solver is already running");
        if (!usable_) throw std::runtime_error("Skeletonization solver must be recreated after a failed native step");
        return lock;
    }

    void check_geometry_ready() const {
        const auto& mesh=mcs_.meso_skeleton();
        if (num_vertices(mesh)>static_cast<std::size_t>(index_limit/3))
            throw std::runtime_error("Meso-skeleton exceeds native solver row capacity");
        // CGAL 首次居中需要未改拓扑的顶点编号来建 Voronoi pole 表。
        if (topology_started_ && !geometry_done_ && mcs_.is_medially_centered())
            throw std::runtime_error("Run geometry before the first medial-axis remeshing step");
    }

    void require_unpinned() const {
        if (pinned_) throw std::invalid_argument("Pinned input vertices are supported only for geometry contraction");
    }

    void check_result() const {
        const auto& mesh=mcs_.meso_skeleton();
        if (num_vertices(mesh)==0 || num_vertices(mesh)>static_cast<std::size_t>(index_limit/3) ||
            num_faces(mesh)>static_cast<std::size_t>(index_limit))
            throw std::runtime_error("Invalid meso-skeleton vertex or face count");
        for (auto v:vertices(mesh)) {
            const auto& p=v->point();
            if (!std::isfinite(p.x()) || !std::isfinite(p.y()) || !std::isfinite(p.z()))
                throw std::runtime_error("CGAL produced a nonfinite meso-skeleton point");
        }
    }

    void geometry_step(bool full,bool until_convergence) {
        const auto lock=acquire();
        check_geometry_ready();
        if (full) require_unpinned();
        nb::gil_scoped_release release;
        try {
            if (until_convergence) mcs_.contract_until_convergence();
            else if (full) mcs_.contract();
            else mcs_.contract_geometry();
            check_result();
        } catch (...) {
            // 原生步骤可能在异常前已修改 meso 状态；不让调用方继续使用坏对象。
            usable_=false;
            throw;
        }
        geometry_done_=true;
        topology_started_=topology_started_||full;
    }

    std::size_t remesh_step(bool split) {
        const auto lock=acquire();
        require_unpinned();
        nb::gil_scoped_release release;
        try {
            const auto changed=split?mcs_.split_faces():mcs_.collapse_edges();
            check_result();
            topology_started_=topology_started_||changed!=0;
            return changed;
        } catch (...) {
            usable_=false;
            throw;
        }
    }

public:
    Staged_skeletonization(mesh_query::VRef v,mesh_query::FRef f,int max_iterations,
        double area_variation_factor,bool medial,double quality,double medial_weight,
        double min_edge_length,double max_triangle_angle)
        : input_(checked_skeleton_mesh(v,f)),mcs_(input_) {
        check_stopping(max_iterations,area_variation_factor);
        if (!std::isfinite(quality) || quality<=0. || !std::isfinite(quality*quality))
            throw std::invalid_argument("quality_speed_tradeoff must be a positive representable weight");
        if (!std::isfinite(medial_weight) || medial_weight<0. || !std::isfinite(medial_weight*medial_weight))
            throw std::invalid_argument("medially_centered_speed_tradeoff must be nonnegative and finite");
        if (!std::isfinite(min_edge_length) || (min_edge_length<0. && min_edge_length!=-1.) ||
            !std::isfinite(min_edge_length*min_edge_length))
            throw std::invalid_argument("min_edge_length must be nonnegative and finite");
        if (!std::isfinite(max_triangle_angle) || max_triangle_angle<=90. || max_triangle_angle>180.)
            throw std::invalid_argument("max_triangle_angle must be greater than 90 and at most 180 degrees");
        mcs_.set_max_iterations(static_cast<std::size_t>(max_iterations));
        mcs_.set_area_variation_factor(area_variation_factor);
        mcs_.set_is_medially_centered(medial);
        mcs_.set_quality_speed_tradeoff(quality);
        mcs_.set_medially_centered_speed_tradeoff(medial_weight);
        if (min_edge_length>=0.) mcs_.set_min_edge_length(min_edge_length);
        mcs_.set_max_triangle_angle(max_triangle_angle*(CGAL_PI/180.));
    }

    void set_fixed_vertices(const Eigen::VectorXi& ids) {
        const auto lock=acquire();
        // 上游按 meso 顶点的第一个输入顶点查找；拆出的新点可不对应任何输入点。
        if (topology_started_) throw std::invalid_argument("Set fixed vertices before local remeshing");
        std::set<int> unique;
        for (int i:ids) {
            if (i<0 || static_cast<std::size_t>(i)>=input_.number_of_vertices())
                throw std::invalid_argument("Fixed skeleton input vertex index out of range");
            unique.insert(i);
        }
        if (unique.empty()) return;
        std::vector<Mesh::Vertex_index> points;
        points.reserve(unique.size());
        for (int i:unique) points.emplace_back(i);
        mcs_.set_fixed_vertices(points.begin(),points.end());
        pinned_=true;
    }

    void contract_geometry() { geometry_step(false,false); }
    void contract() { geometry_step(true,false); }
    void contract_until_convergence() { geometry_step(true,true); }
    std::size_t collapse_edges() { return remesh_step(false); }
    std::size_t split_faces() { return remesh_step(true); }

    std::size_t detect_degeneracies() {
        const auto lock=acquire();
        nb::gil_scoped_release release;
        try {
            return mcs_.detect_degeneracies();
        } catch (...) {
            usable_=false;
            throw;
        }
    }

    auto get_meso_skeleton() {
        const auto lock=acquire();
        nb::gil_scoped_release release;
        check_result();
        const auto& mesh=mcs_.meso_skeleton();
        using Vertex=boost::graph_traits<Skeletonization::Meso_skeleton>::vertex_descriptor;
        std::map<Vertex,int> ids;
        compas::RowMatrixXd v(num_vertices(mesh),3);
        compas::RowMatrixXi f(num_faces(mesh),3);
        Eigen::VectorXi offsets(v.rows()+1),source_ids(input_.number_of_vertices());
        std::vector<bool> seen(input_.number_of_vertices(),false);
        Eigen::Index row=0,cursor=0;
        offsets[0]=0;
        for (Vertex vertex:vertices(mesh)) {
            const auto& point=vertex->point();
            ids.emplace(vertex,static_cast<int>(row));
            v.row(row)<<point.x(),point.y(),point.z();
            for (auto source:vertex->vertices) {
                const auto i=static_cast<std::size_t>(source.idx());
                if (i>=seen.size() || seen[i])
                    throw std::runtime_error("Invalid meso-skeleton input vertex mapping");
                source_ids(cursor++)=static_cast<int>(i);
                seen[i]=true;
            }
            offsets(++row)=static_cast<int>(cursor);
        }
        if (cursor!=source_ids.rows()) throw std::runtime_error("Incomplete meso-skeleton input vertex mapping");
        row=0;
        for (auto face:faces(mesh)) {
            const auto first=halfedge(face,mesh);
            auto h=first;
            for (int j=0;j<3;++j) {
                f(row,j)=ids.at(target(h,mesh));
                h=next(h,mesh);
            }
            if (h!=first) throw std::runtime_error("Meso-skeleton contains a nontriangular face");
            ++row;
        }
        return SkeletonGraph{std::move(v),std::move(f),std::move(offsets),std::move(source_ids)};
    }

    SkeletonGraph get_skeleton_graph() {
        const auto lock=acquire();
        if (!geometry_done_) throw std::invalid_argument("Contract the meso-skeleton before graph conversion");
        nb::gil_scoped_release release;
        Skeletonization::Skeleton skeleton;
        mcs_.convert_to_skeleton(skeleton);
        return export_graph(skeleton,static_cast<Eigen::Index>(input_.number_of_vertices()));
    }
};
}

SkeletonGraph pmp_mesh_skeleton_graph(mesh_query::VRef vertices,mesh_query::FRef faces,
                                      int max_iterations,double area_variation_factor)
{
    check_stopping(max_iterations,area_variation_factor);
    auto mesh=checked_skeleton_mesh(vertices,faces);
    Skeletonization::Skeleton skeleton;
    Skeletonization mcs(mesh);
    mcs.set_max_iterations(static_cast<std::size_t>(max_iterations));
    mcs.set_area_variation_factor(area_variation_factor);
    mcs(skeleton);
    return export_graph(skeleton,vertices.rows());
}

NB_MODULE(_skeletonization, m)
{
    using namespace nanobind::literals;
    m.def("get_mesh_skeleton_graph", &pmp_mesh_skeleton_graph, "vertices"_a, "faces"_a,
          nanobind::kw_only(), "max_iterations"_a = 500, "area_variation_factor"_a = 0.0001);
    nb::class_<Staged_skeletonization>(m,"_StagedSkeletonization")
        .def(nb::init<mesh_query::VRef,mesh_query::FRef,int,double,bool,double,double,double,double>())
        .def("set_fixed_vertices",&Staged_skeletonization::set_fixed_vertices)
        .def("contract_geometry",&Staged_skeletonization::contract_geometry)
        .def("contract",&Staged_skeletonization::contract)
        .def("contract_until_convergence",&Staged_skeletonization::contract_until_convergence)
        .def("collapse_edges",&Staged_skeletonization::collapse_edges)
        .def("split_faces",&Staged_skeletonization::split_faces)
        .def("detect_degeneracies",&Staged_skeletonization::detect_degeneracies)
        .def("get_meso_skeleton",&Staged_skeletonization::get_meso_skeleton)
        .def("get_skeleton_graph",&Staged_skeletonization::get_skeleton_graph);
}
