// VSA 网格桥接及近似输出的校验状态。
#pragma once
#include "checked_mesh_query.h"
#include <cstddef>
#include <utility>
#include <vector>

namespace surface_approximation {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using Points=compas::RowMatrixXd;
using Faces=compas::RowMatrixXi;

enum Status { NOT_REQUESTED, READY, DEGENERATE_PROXIES, CGAL_NON_MANIFOLD, INVALID_OUTPUT, DIFFERENT_TOPOLOGY };

struct Topology {
    std::size_t boundary_loops=0;
    std::vector<std::size_t> component_loops;
    std::vector<std::size_t> face_components;
    std::vector<std::pair<std::size_t,std::ptrdiff_t>> signature;

    bool operator==(const Topology& right) const { return signature==right.signature; }
};

Mesh validate_input(VRef v,FRef f,Topology& topology,bool allow_disconnected=false);
Status validate_output(VRef v,Faces& f,const Topology& original);
}
