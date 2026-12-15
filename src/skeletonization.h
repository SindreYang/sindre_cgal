// CGAL 平均曲率流骨架的原生索引图输出。
#pragma once

#include "compas.h"

using SkeletonGraph = std::tuple<compas::RowMatrixXd, compas::RowMatrixXi, Eigen::VectorXi, Eigen::VectorXi>;

// 返回骨架点、边、原网格顶点分组偏移及原顶点索引。
SkeletonGraph pmp_mesh_skeleton_graph(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    Eigen::Ref<const compas::RowMatrixXi> faces,
    int max_iterations = 500,
    double area_variation_factor = 0.0001);
