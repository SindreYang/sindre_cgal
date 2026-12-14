// CGAL 形状直径与曲面分割；输出逐面保留原输入顺序。
#include "checked_mesh_query.h"
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/mesh_segmentation.h>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <unordered_set>

namespace {
using namespace mesh_query;

compas::RowMatrixXd shape_diameter(VRef v, FRef f, int rays, double cone_angle, bool normalized)
{
    if (rays < 1 || !std::isfinite(cone_angle) || cone_angle <= 0.0 || cone_angle >= 180.0) {
        throw std::invalid_argument("Expected positive rays and a cone angle between 0 and 180 degrees");
    }
    auto mesh = make_query_mesh(v, f);
    if (mesh.number_of_faces() == 0 || !CGAL::is_closed(mesh)) {
        throw std::invalid_argument("Shape diameter requires a closed triangle surface");
    }
    auto values = mesh.add_property_map<Mesh::Face_index, double>("f:sdf", -1.0).first;
    CGAL::sdf_values(mesh, values, cone_angle * std::numbers::pi_v<double> / 180.0,
                     static_cast<std::size_t>(rays), false);
    bool valid = false;
    for (auto face : mesh.faces()) {
        const auto value = values[face];
        if (!std::isfinite(value)) throw std::runtime_error("Non-finite shape diameter");
        valid |= value >= 0.0;
    }
    if (!valid) throw std::runtime_error("No shape diameter could be computed; check outward orientation");
    if (normalized) CGAL::sdf_values_postprocessing(mesh, values);
    compas::RowMatrixXd result(f.rows(), 1);
    for (auto face : mesh.faces()) result(face.idx(), 0) = values[face];
    if (!result.allFinite() || (normalized && ((result.array() < 0.0).any() || (result.array() > 1.0).any()))) {
        throw std::runtime_error("Invalid shape diameter after postprocessing");
    }
    return result;
}

std::tuple<compas::RowMatrixXi, std::size_t>
segment(VRef v, FRef f, VRef scores, int clusters, double smoothing, bool output_cluster_ids)
{
    if (f.rows() == 0 || clusters < 1 || clusters > f.rows()) {
        throw std::invalid_argument("clusters must be between 1 and the number of faces");
    }
    if (scores.cols() != 1 || scores.rows() != f.rows() || !scores.allFinite()
        || (scores.array() < 0.0).any() || (scores.array() > 1.0).any()) {
        throw std::invalid_argument("Expected one finite normalized score in [0, 1] per face");
    }
    if (!std::isfinite(smoothing) || smoothing < 0.0 || smoothing > 1.0) {
        throw std::invalid_argument("smoothing must be between 0 and 1");
    }
    if (clusters > 1) {
        // CGAL 6.2.1 seeds K-means++ after log-normalizing the scores.
        // Distinct raw scores can round to the same value in that transform.
        constexpr double alpha = 5.0;
        const double log_scale = std::log(alpha + 1.0);
        const auto requested_clusters = static_cast<std::size_t>(clusters);
        std::unordered_set<double> effective_scores;
        for (Eigen::Index i = 0; i < scores.rows() && effective_scores.size() < requested_clusters; ++i) {
            effective_scores.insert(std::log(scores(i, 0) * alpha + 1.0) / log_scale);
        }
        if (effective_scores.size() < requested_clusters) {
            throw std::invalid_argument("clusters cannot exceed the number of distinct effective scores");
        }
    }
    auto mesh = make_query_mesh(v, f);
    auto values = mesh.add_property_map<Mesh::Face_index, double>("f:sdf", 0.0).first;
    auto labels = mesh.add_property_map<Mesh::Face_index, std::size_t>("f:segments", 0).first;
    for (auto face : mesh.faces()) values[face] = scores(face.idx(), 0);
    const auto n = CGAL::segmentation_from_sdf_values(mesh, values, labels,
        static_cast<std::size_t>(clusters), smoothing, output_cluster_ids);
    compas::RowMatrixXi result(f.rows(), 1);
    for (auto face : mesh.faces()) {
        if (labels[face] >= n) throw std::runtime_error("Invalid segment index from CGAL");
        result(face.idx(), 0) = static_cast<int>(labels[face]);
    }
    return {std::move(result), n};
}
} // namespace

NB_MODULE(_mesh_segmentation, m)
{
    m.def("shape_diameter", &shape_diameter, "vertices"_a, "faces"_a, "rays"_a,
          "cone_angle"_a, "normalized"_a);
    m.def("segment", &segment, "vertices"_a, "faces"_a, "scores"_a, "clusters"_a, "smoothing"_a,
          "output_cluster_ids"_a = false);
}
