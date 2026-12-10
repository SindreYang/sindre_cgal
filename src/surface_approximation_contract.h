// VSA 网格桥接及近似输出的校验状态。
#pragma once
#include "checked_mesh_query.h"
#include <cstddef>

namespace surface_approximation {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using Points=compas::RowMatrixXd;
using Faces=compas::RowMatrixXi;

enum Status { NOT_REQUESTED, READY, DEGENERATE_PROXIES, CGAL_NON_MANIFOLD, INVALID_OUTPUT, DIFFERENT_TOPOLOGY };

struct Topology {
    std::size_t boundary_loops;
    std::ptrdiff_t euler;
    bool operator==(const Topology&) const = default;
};

Mesh validate_input(VRef v,FRef f,Topology& topology);
Status validate_output(VRef v,Faces& f,const Topology& original);
}
