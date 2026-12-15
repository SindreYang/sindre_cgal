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
#include <vector>

namespace PMP = CGAL::Polygon_mesh_processing;
using Skeletonization = CGAL::Mean_curvature_flow_skeletonization<compas::Mesh>;

SkeletonGraph pmp_mesh_skeleton_graph(mesh_query::VRef vertices, mesh_query::FRef faces,
                                      int max_iterations, double area_variation_factor)
{
    if (max_iterations < 1 || max_iterations > 10000) {
        throw std::invalid_argument("max_iterations must be between 1 and 10000");
    }
    if (!std::isfinite(area_variation_factor) || area_variation_factor < 0.0 ||
        area_variation_factor > 1.0) {
        throw std::invalid_argument("area_variation_factor must be finite and between 0 and 1");
    }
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

    Skeletonization::Skeleton skeleton;
    Skeletonization mcs(mesh);
    mcs.set_max_iterations(static_cast<std::size_t>(max_iterations));
    mcs.set_area_variation_factor(area_variation_factor);
    mcs(skeleton);

    const auto node_count = boost::num_vertices(skeleton);
    const auto edge_count = boost::num_edges(skeleton);
    const auto limit = static_cast<std::size_t>((std::numeric_limits<int>::max)());
    if (node_count == 0 || node_count >= limit || edge_count > limit) {
        throw std::runtime_error("Skeleton graph is empty or exceeds the index limit");
    }

    // CGAL 的 vecS 顶点描述符可直接用作骨架点的行索引。
    compas::RowMatrixXd nodes(node_count, 3);
    compas::RowMatrixXi edges(edge_count, 2);
    Eigen::VectorXi offsets(node_count + 1), source_ids(vertices.rows());
    std::vector<bool> seen(vertices.rows(), false);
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
    if (!nodes.allFinite() || cursor != vertices.rows()) {
        throw std::runtime_error("Incomplete or nonfinite skeleton graph");
    }
    Eigen::Index i = 0;
    for (auto edge : CGAL::make_range(boost::edges(skeleton))) {
        edges.row(i++) << static_cast<int>(boost::source(edge, skeleton)),
                          static_cast<int>(boost::target(edge, skeleton));
    }
    return {std::move(nodes), std::move(edges), std::move(offsets), std::move(source_ids)};
}

NB_MODULE(_skeletonization, m)
{
    using namespace nanobind::literals;
    m.def("get_mesh_skeleton_graph", &pmp_mesh_skeleton_graph, "vertices"_a, "faces"_a,
          nanobind::kw_only(), "max_iterations"_a = 500, "area_variation_factor"_a = 0.0001);
}
