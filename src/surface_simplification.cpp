// CGAL 边折叠：保持指定边的位置，并输出重新编号的三角网格。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Surface_mesh_simplification/edge_collapse.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Bounded_normal_change_filter.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Constrained_placement.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/LindstromTurk_placement.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <vector>

namespace SMS = CGAL::Surface_mesh_simplification;
using mesh_query::Mesh;

namespace {
// 以实际边数为停止条件；保护约束也可能使折叠提前结束。
struct EdgeBudget
{
    std::size_t target;
    template<class Cost, class Profile>
    bool operator()(const Cost&, const Profile&, std::size_t, std::size_t current) const
    {
        return current <= target;
    }
};

// 折叠可用边，不修改输入数组。
std::tuple<compas::RowMatrixXd, compas::RowMatrixXi> simplify(
    mesh_query::VRef v, mesh_query::FRef f, double ratio, bool preserve_boundary,
    mesh_query::FRef features)
{
    if (!std::isfinite(ratio) || ratio <= 0.0 || ratio > 1.0) {
        throw std::invalid_argument("Edge ratio must be in (0, 1]");
    }
    if (features.cols() != 2) {
        throw std::invalid_argument("Expected Kx2 feature edge indices");
    }
    auto mesh = mesh_query::make_query_mesh(v, f);
    if (mesh.number_of_faces() == 0 || !CGAL::is_valid_polygon_mesh(mesh)) {
        throw std::invalid_argument("Expected a nonempty valid triangle mesh");
    }
    for (auto index : mesh.vertices()) {
        if (mesh.is_isolated(index)) {
            throw std::invalid_argument("Isolated vertices are not supported");
        }
    }
    std::vector<Mesh::Halfedge_index> non_manifold;
    CGAL::Polygon_mesh_processing::non_manifold_vertices(mesh, std::back_inserter(non_manifold));
    if (!non_manifold.empty()) {
        throw std::invalid_argument("Non-manifold vertices are not supported");
    }

    auto locked = mesh.add_property_map<Mesh::Edge_index, bool>("e:locked", false).first;
    if (preserve_boundary) {
        for (auto e : mesh.edges()) {
            locked[e] = mesh.is_border(e);
        }
    }
    for (Eigen::Index i = 0; i < features.rows(); ++i) {
        const int a = features(i, 0), b = features(i, 1);
        if (a < 0 || b < 0 || a >= v.rows() || b >= v.rows() || a == b) {
            throw std::invalid_argument("Invalid feature edge indices");
        }
        auto h = mesh.halfedge(Mesh::Vertex_index(a), Mesh::Vertex_index(b));
        if (!h.is_valid()) {
            throw std::invalid_argument("Feature edge is not in the input mesh");
        }
        locked[mesh.edge(h)] = true;
    }

    const auto budget = std::max<std::size_t>(
        1, static_cast<std::size_t>(std::ceil(ratio * mesh.number_of_edges())));
    if (budget < mesh.number_of_edges()) {
        using Placement = SMS::Constrained_placement<SMS::LindstromTurk_placement<Mesh>, decltype(locked)>;
        SMS::edge_collapse(mesh, EdgeBudget{budget},
            CGAL::parameters::edge_is_constrained_map(locked)
                .get_placement(Placement(locked))
                .filter(SMS::Bounded_normal_change_filter<>()));
    }

    if (mesh.number_of_faces() == 0 || !CGAL::is_valid_polygon_mesh(mesh)) {
        throw std::runtime_error("Simplification produced an invalid triangle mesh");
    }
    for (auto f : mesh.faces()) {
        const auto h = mesh.halfedge(f);
        const auto& a = mesh.point(mesh.source(h));
        const auto& b = mesh.point(mesh.target(h));
        const auto& c = mesh.point(mesh.target(mesh.next(h)));
        if (CGAL::collinear(a, b, c)) {
            throw std::runtime_error("Simplification produced a degenerate triangle");
        }
    }
    mesh.collect_garbage();
    return compas::mesh_to_vertices_and_faces(mesh);
}
} // namespace

NB_MODULE(_surface_simplification, m)
{
    using namespace nanobind::literals;
    m.def("simplify", &simplify, "vertices"_a, "faces"_a, "edge_ratio"_a,
          "preserve_boundary"_a, "feature_edges"_a);
}
