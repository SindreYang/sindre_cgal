// 新网格查询共用的严格三角面转换。
#pragma once
#include "compas.h"
#include <limits>
#include <stdexcept>

namespace mesh_query {
using Mesh = compas::Mesh;
using VRef = Eigen::Ref<const compas::RowMatrixXd>;
using FRef = Eigen::Ref<const compas::RowMatrixXi>;

// 校验拓扑和索引，禁止原生转换静默丢面。
inline Mesh make_query_mesh(VRef v, FRef f)
{
    const auto limit = (std::numeric_limits<int>::max)();
    if (v.cols() != 3 || f.cols() != 3 || !v.allFinite() || v.rows() > limit || f.rows() > limit) {
        throw std::invalid_argument("Expected finite vertices and 32-bit triangle indices");
    }
    const auto point = [&](int i) { return compas::Point(v(i,0), v(i,1), v(i,2)); };
    for (Eigen::Index i = 0; i < f.rows(); ++i) {
        if ((f.row(i).array() < 0).any() || (f.row(i).array() >= v.rows()).any()) {
            throw std::invalid_argument("Face index out of range");
        }
        if (CGAL::collinear(point(f(i,0)), point(f(i,1)), point(f(i,2)))) {
            throw std::invalid_argument("Degenerate triangle");
        }
    }
    auto mesh = compas::mesh_from_vertices_and_faces(v, f);
    if (mesh.number_of_faces() != static_cast<std::size_t>(f.rows())) {
        throw std::invalid_argument("Invalid mesh topology: triangle insertion rejected");
    }
    return mesh;
}

} // namespace mesh_query
