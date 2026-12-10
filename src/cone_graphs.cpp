// 原生 Theta / Yao 平面锥图，保留输入序号并返回无向边的欧氏长度。
#include "compas.h"
#include <CGAL/Construct_theta_graph_2.h>
#include <CGAL/Construct_yao_graph_2.h>
#include <algorithm>
#include <nanobind/stl/pair.h>
#include <cmath>
#include <limits>
#include <set>

namespace {
using K = compas::Kernel;
using P = K::Point_2;
using Graph = boost::adjacency_list<boost::listS, boost::vecS, boost::undirectedS, P>;
using Matrix = compas::RowMatrixXd;

std::pair<compas::RowMatrixXi, Eigen::VectorXd>
make_graph(const Matrix& rows, unsigned int cones, const Matrix& direction, int selection, bool yao)
{
    if (rows.cols() != 2 || !rows.allFinite() || rows.rows() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Expected finite Nx2 points with int32-compatible indices");
    if (cones < 2 || cones > 4096)
        throw std::invalid_argument("Expected between 2 and 4096 cones");
    if (direction.rows() != 1 || direction.cols() != 2 || !direction.allFinite() || direction.isZero(0))
        throw std::invalid_argument("Expected a finite nonzero plane direction");
    if (selection < 0 || selection > 2) throw std::invalid_argument("Invalid cone selection");

    std::vector<P> points;
    std::set<P, K::Less_xy_2> unique;
    points.reserve(rows.rows());
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        P p(rows(i,0), rows(i,1));
        if (!unique.insert(p).second) throw std::invalid_argument("Coincident input points are ambiguous");
        points.push_back(p);
    }
    Graph graph;
    if (points.size() >= 2) {
        const double max_component = direction.cwiseAbs().maxCoeff();
        const K::Direction_2 ray(direction(0,0) / max_component, direction(0,1) / max_component);
        const auto subset = static_cast<CGAL::Cones_selected>(selection);
        if (yao) CGAL::Construct_yao_graph_2<K, Graph>(cones, ray, subset)(points.begin(), points.end(), graph);
        else CGAL::Construct_theta_graph_2<K, Graph>(cones, ray, subset)(points.begin(), points.end(), graph);
    }
    std::set<std::pair<int, int>> edges;
    const auto [begin, end] = boost::edges(graph);
    for (auto it = begin; it != end; ++it) {
        int a = static_cast<int>(boost::source(*it, graph)), b = static_cast<int>(boost::target(*it, graph));
        if (a != b) edges.emplace(std::min(a,b), std::max(a,b));
    }
    compas::RowMatrixXi indices(edges.size(), 2);
    Eigen::VectorXd lengths(edges.size());
    Eigen::Index i = 0;
    for (const auto& [a,b] : edges) {
        indices.row(i) << a, b;
        lengths(i) = std::hypot(rows(a,0) - rows(b,0), rows(a,1) - rows(b,1));
        if (!std::isfinite(lengths(i))) throw std::overflow_error("Edge length exceeds float64");
        ++i;
    }
    return {indices, lengths};
}
}

NB_MODULE(_cone_graphs, m)
{
    m.def("make_graph", &make_graph, "points"_a, "cones"_a, "direction"_a, "selection"_a, "yao"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
