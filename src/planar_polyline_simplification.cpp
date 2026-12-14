// CGAL 约束三角剖分上的二维折线联合简化。
#include "compas.h"

#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Constrained_triangulation_plus_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polyline_simplification_2/Squared_distance_cost.h>
#include <CGAL/Polyline_simplification_2/Vertex_base_2.h>
#include <CGAL/Polyline_simplification_2/Stop_below_count_threshold.h>
#include <CGAL/Polyline_simplification_2/simplify.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
namespace PS = CGAL::Polyline_simplification_2;
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = Kernel::Point_2;
using Vertex = PS::Vertex_base_2<Kernel>;
using Face = CGAL::Constrained_triangulation_face_base_2<Kernel>;
using Tds = CGAL::Triangulation_data_structure_2<Vertex, Face>;
using Cdt = CGAL::Constrained_Delaunay_triangulation_2<Kernel, Tds, CGAL::Exact_intersections_tag>;
using Network = CGAL::Constrained_triangulation_plus_2<Cdt>;
using Matrix = compas::RowMatrixXd;
using Rows = Eigen::Ref<const Matrix>;
using Ints = Eigen::Ref<const Eigen::VectorXi>;

// 若交点必须舍入，拒绝转换后新增的交会或线段坍缩。
void verify_rounded_network(const std::vector<Point>& points, Ints offsets, Ints closed, std::size_t distinct)
{
    Network rounded;
    std::vector<Network::Constraint_id> ids;
    for (Eigen::Index i = 0; i < closed.size(); ++i) {
        ids.push_back(rounded.insert_constraint(points.begin() + offsets[i], points.begin() + offsets[i + 1], closed[i] != 0));
    }
    if (rounded.number_of_vertices() != distinct) {
        throw std::runtime_error("Rounding changed planar polyline topology");
    }
    for (Eigen::Index i = 0; i < closed.size(); ++i) {
        if (rounded.vertices_in_constraint(ids[i]).size() != static_cast<std::size_t>(offsets[i + 1] - offsets[i] + closed[i])) {
            throw std::runtime_error("Rounding changed planar polyline junctions");
        }
    }
}

std::tuple<Matrix, Eigen::VectorXi> simplify(Rows points, Ints offsets, Ints closed, double tolerance, int target_vertex_count)
{
    if (target_vertex_count < 0) {
        throw std::invalid_argument("Expected a positive target_vertex_count or zero to disable");
    }
    if (!std::isfinite(tolerance) || tolerance < 0.) {
        throw std::invalid_argument("Planar simplification tolerance must be finite and nonnegative");
    }
    if (points.cols() != 2 || !points.allFinite() ||
        offsets.size() != closed.size() + 1 || offsets[0] != 0 || offsets[offsets.size() - 1] != points.rows()) {
        throw std::invalid_argument("Expected finite Nx2 points and consistent polyline offsets");
    }
    Network network;
    std::vector<Network::Constraint_id> ids;
    for (Eigen::Index i = 0; i < closed.size(); ++i) {
        const int a = offsets[i], b = offsets[i + 1];
        if (a < 0 || b > points.rows() || b <= a || (closed[i] != 0 && closed[i] != 1)) {
            throw std::invalid_argument("Invalid planar polyline offsets or flags");
        }
        const bool loop = closed[i] != 0;
        if (b - a < (loop ? 3 : 2)) {
            throw std::invalid_argument("A closed polyline needs three vertices, and an open polyline needs two");
        }
        std::vector<Point> line;
        for (int j = a; j < b; ++j) {
            const Point p(points(j, 0), points(j, 1));
            if (!line.empty() && p == line.back()) {
                throw std::invalid_argument("Adjacent polyline vertices must be distinct");
            }
            line.push_back(p);
        }
        if (line.front() == line.back()) {
            throw std::invalid_argument("Polyline endpoints must be distinct; use closed=True without a repeated endpoint");
        }
        if (loop && std::set<Point>(line.begin(), line.end()).size() < 3) {
            throw std::invalid_argument("A closed polyline needs three distinct vertices");
        }
        if (loop && std::all_of(line.begin() + 2, line.end(), [&](const Point& p) {
                return CGAL::collinear(line[0], line[1], p);
            })) {
            throw std::invalid_argument("Closed polyline vertices must not be collinear");
        }
        ids.push_back(network.insert_constraint(line.begin(), line.end(), loop));
    }

    // 成本是点到替代线段的平方距离；比较在原生精确算术内完成。
    const bool has_auxiliary_vertex = network.dimension() == 1;
    if (has_auxiliary_vertex) {
        // 给共线网络补一个不属于任何约束的精确点，只用于二维邻域计算。
        auto v = network.finite_vertices_begin();
        const Point p = v->point(), q = (++v)->point();
        network.insert(Point(p.x() - (q.y() - p.y()), p.y() + (q.x() - p.x())));
    }
    if (network.dimension() == 2) {
        const Kernel::FT limit = CGAL::square(Kernel::FT(tolerance));
        const PS::Stop_below_count_threshold stop_count(static_cast<std::size_t>(target_vertex_count) + has_auxiliary_vertex);
        const auto stop = [&](const auto& graph, auto vertex, const auto& cost, std::size_t initial, std::size_t current) {
            return cost > limit || (target_vertex_count > 0 && stop_count(graph, vertex, cost, initial, current));
        };
        PS::simplify(network, PS::Squared_distance_cost(), stop);
    }
    std::vector<Point> rounded;
    std::map<Point, Point> rounded_to_exact;
    bool rounded_any = false;
    Eigen::VectorXi ranges(offsets.size());
    ranges[0] = 0;
    for (Eigen::Index i = 0; i < closed.size(); ++i) {
        auto span = network.vertices_in_constraint(ids[i]);
        if (span.size() < static_cast<std::size_t>(closed[i] ? 4 : 2)) {
            throw std::runtime_error("Planar simplification removed an entire polyline");
        }
        auto it = span.begin();
        const auto size = span.size() - closed[i];
        for (std::size_t j = 0; j < size; ++j, ++it) {
            const auto& p = (*it)->point();
            const double x = CGAL::to_double(p.x()), y = CGAL::to_double(p.y());
            if (!std::isfinite(x) || !std::isfinite(y)) {
                throw std::overflow_error("Simplified coordinates exceed float64 range");
            }
            const Point q(x, y);
            auto [entry, inserted] = rounded_to_exact.emplace(q, p);
            if (!inserted && entry->second != p) {
                throw std::runtime_error("Rounding merged distinct planar vertices");
            }
            rounded_any |= q != p;
            rounded.push_back(q);
        }
        if (rounded.size() >= static_cast<std::size_t>((std::numeric_limits<int>::max)())) {
            throw std::overflow_error("Simplified polylines exceed the index limit");
        }
        ranges[i + 1] = static_cast<int>(rounded.size());
    }
    if (rounded_any) {
        verify_rounded_network(rounded, ranges, closed, rounded_to_exact.size());
    }
    Matrix out(rounded.size(), 2);
    for (std::size_t i = 0; i < rounded.size(); ++i) {
        out.row(i) << CGAL::to_double(rounded[i].x()), CGAL::to_double(rounded[i].y());
    }
    return {std::move(out), std::move(ranges)};
}
} // namespace

NB_MODULE(_planar_polyline_simplification, m)
{
    using namespace nanobind::literals;
    m.def("simplify", &simplify, "points"_a, "offsets"_a, "closed"_a, "tolerance"_a, "target_vertex_count"_a = 0);
}
