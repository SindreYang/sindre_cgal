// 控制点驱动的三角曲面形变；固定 ROI 之外的顶点。
#include "checked_mesh_query.h"
#include <CGAL/Surface_mesh_deformation.h>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace {
using namespace mesh_query;

template<CGAL::Deformation_algorithm_tag Method>
void solve(Mesh& mesh, FRef roi, FRef controls, VRef targets, unsigned iterations, double tolerance, double alpha)
{
    CGAL::Surface_mesh_deformation<Mesh, CGAL::Default, CGAL::Default, Method> solver(mesh);
    for (Eigen::Index i = 0; i < roi.rows(); ++i) {
        solver.insert_roi_vertex(Mesh::Vertex_index(roi(i,0)));
    }
    for (Eigen::Index i = 0; i < controls.rows(); ++i) {
        solver.insert_control_vertex(Mesh::Vertex_index(controls(i,0)));
    }
    if (!solver.preprocess()) {
        throw std::runtime_error("Deformation system is singular; constrain each movable component");
    }
    for (Eigen::Index i = 0; i < controls.rows(); ++i) {
        solver.set_target_position(Mesh::Vertex_index(controls(i,0)),
                                   compas::Point(targets(i,0), targets(i,1), targets(i,2)));
    }
    // 仅 SRE-ARAP 有旋转平滑能量项，其他策略维持原生行为。
    if constexpr (Method == CGAL::SRE_ARAP) {
        solver.set_sre_arap_alpha(alpha);
    }
    solver.deform(iterations, tolerance);
}

compas::RowMatrixXd deform(VRef vertices, FRef faces, FRef roi, FRef controls, VRef targets,
                          unsigned iterations, double tolerance, const std::string& method, double alpha)
{
    if (roi.cols() != 1 || controls.cols() != 1 || controls.rows() == 0 ||
        targets.cols() != 3 || targets.rows() != controls.rows() || !targets.allFinite()) {
        throw std::invalid_argument("Expected ROI indices and at least one control with a finite XYZ target");
    }
    if (iterations == 0 || !std::isfinite(tolerance) || tolerance < 0) {
        throw std::invalid_argument("Expected positive iterations and finite non-negative tolerance");
    }
    if (!std::isfinite(alpha) || alpha < 0 || (method != "sre_arap" && alpha != 0.02)) {
        throw std::invalid_argument("Expected finite non-negative SRE-ARAP alpha only for sre_arap");
    }
    auto mesh = make_query_mesh(vertices, faces);
    if (mesh.number_of_faces() == 0) throw std::invalid_argument("Deformation requires a nonempty mesh");

    std::vector<unsigned char> movable(vertices.rows(), 0), constrained(vertices.rows(), 0);
    for (Eigen::Index i = 0; i < roi.rows(); ++i) {
        const int j = roi(i,0);
        if (j < 0 || j >= vertices.rows() || movable[j] || mesh.is_isolated(Mesh::Vertex_index(j))) {
            throw std::invalid_argument("ROI indices must be distinct valid surface vertices");
        }
        movable[j] = 1;
    }
    for (Eigen::Index i = 0; i < controls.rows(); ++i) {
        const int j = controls(i,0);
        if (j < 0 || j >= vertices.rows() || !movable[j] || constrained[j]) {
            throw std::invalid_argument("Control indices must be distinct and belong to the ROI");
        }
        constrained[j] = 1;
    }

    if (method == "arap") {
        solve<CGAL::ORIGINAL_ARAP>(mesh, roi, controls, targets, iterations, tolerance, alpha);
    } else if (method == "spokes_and_rims") {
        solve<CGAL::SPOKES_AND_RIMS>(mesh, roi, controls, targets, iterations, tolerance, alpha);
    } else if (method == "sre_arap") {
        solve<CGAL::SRE_ARAP>(mesh, roi, controls, targets, iterations, tolerance, alpha);
    } else {
        throw std::invalid_argument("Unsupported deformation method");
    }

    compas::RowMatrixXd output(vertices.rows(), 3);
    for (auto v : mesh.vertices()) {
        const auto p = mesh.point(v);
        output.row(v.idx()) << p.x(), p.y(), p.z();
        if (!movable[v.idx()] && (output.row(v.idx()).array() != vertices.row(v.idx()).array()).any()) {
            throw std::runtime_error("A vertex outside the ROI moved unexpectedly");
        }
    }
    if (!output.allFinite()) throw std::runtime_error("Deformation produced non-finite positions");
    for (Eigen::Index i = 0; i < controls.rows(); ++i) {
        // 原生控制点是硬约束；明显偏离意味着求解未生效。
        const auto diff = (output.row(controls(i,0)) - targets.row(i)).cwiseAbs().maxCoeff();
        if (diff > 1e-11 * (1.0 + targets.row(i).cwiseAbs().maxCoeff())) {
            throw std::runtime_error("Deformation did not reach a control target");
        }
    }
    return output;
}
} // namespace

NB_MODULE(_surface_deformation, m)
{
    m.def("deform", &deform, "vertices"_a, "faces"_a, "roi"_a, "controls"_a,
          "targets"_a, "iterations"_a, "tolerance"_a, "method"_a, "sre_arap_alpha"_a = 0.02);
}
