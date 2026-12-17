// 内部 ARAP 展平入口，单独实例化以控制原生构建内存。
#pragma once
#include "compas.h"
#include <array>
#include <CGAL/Surface_mesh_parameterization/Error_code.h>

namespace surface_uv {
using UVMap = compas::Mesh::Property_map<compas::Mesh::Vertex_index,compas::Kernel::Point_2>;
CGAL::Surface_mesh_parameterization::Error_code arap(
    compas::Mesh& mesh,compas::Mesh::Halfedge_index boundary,UVMap uv,double lambda,
    std::array<int,2> anchors={-1,-1},unsigned iterations=50,double tolerance=1e-6);
}
