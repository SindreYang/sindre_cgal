// 闭壳 Mesh_3 生成与原生 C3T3 转换使用同一个精确类型。
#pragma once
#include "compas.h"
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Polyhedral_mesh_domain_with_features_3.h>
#include <utility>

namespace volume_meshing {
using Mesh_domain = CGAL::Polyhedral_mesh_domain_with_features_3<compas::Kernel,compas::Mesh>;
using Mesh_triangulation = CGAL::Mesh_triangulation_3<Mesh_domain,CGAL::Default,CGAL::Sequential_tag>::type;
using Mesh_complex = CGAL::Mesh_complex_3_in_triangulation_3<
    Mesh_triangulation,Mesh_domain::Corner_index,Mesh_domain::Curve_index>;

// 消耗 Mesh_3 原生复形，将其显式特征重新编号到导出的体网格顶点行。
std::pair<compas::RowMatrixXi,Eigen::VectorXi> convert_mesh_features(
    Mesh_complex&& mesh,const compas::RowMatrixXd& vertices,
    const compas::RowMatrixXi& cells,const Eigen::VectorXi& regions);
}
