// 原生 TDS_2 在已有平面三角网中按指定边执行一次局部翻转。
#include "compas.h"

#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Triangulation_data_structure_2.h>
#include <CGAL/Triangulation_face_base_with_info_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <array>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {

using K = compas::Kernel;
using Point = K::Point_2;
using Tds = CGAL::Triangulation_data_structure_2<CGAL::Triangulation_vertex_base_with_info_2<int, K>,
                                                CGAL::Triangulation_face_base_with_info_2<int, K>>;
using VRef = Eigen::Ref<const compas::RowMatrixXd>;
using FRef = Eigen::Ref<const compas::RowMatrixXi>;
using Matrix = compas::RowMatrixXi;
using Edge = std::pair<int, int>;
struct Side { int face; int slot; };
using Adjacency = std::map<Edge, Side>;

Edge directed(const std::array<int, 3>& f, int slot)
{
    return {f[Tds::ccw(slot)], f[Tds::cw(slot)]};
}

Edge opposite(const Edge& e) { return {e.second, e.first}; }

std::tuple<Matrix, Matrix, Eigen::Vector2i, Eigen::Vector2i>
flip_edge(VRef coordinates, FRef input, int u, int v)
{
    const int cap = (std::numeric_limits<int>::max)() / 3;
    if (coordinates.cols() != 2 || coordinates.rows() < 4 || coordinates.rows() > cap || !coordinates.allFinite()
        || input.cols() != 3 || input.rows() < 2 || input.rows() > cap)
        throw std::invalid_argument("Expected finite planar points and at least two triangles");
    const int count_v = static_cast<int>(coordinates.rows()), count_f = static_cast<int>(input.rows());
    if (u < 0 || v < 0 || u >= count_v || v >= count_v || u == v)
        throw std::invalid_argument("Invalid edge endpoints");
    if ((input.array() < 0).any() || (input.array() >= count_v).any())
        throw std::invalid_argument("Face index out of range");

    std::vector<Point> points;
    points.reserve(count_v);
    std::set<std::pair<double, double>> distinct;
    for (int i = 0; i < count_v; ++i) {
        if (!distinct.emplace(coordinates(i, 0), coordinates(i, 1)).second)
            throw std::invalid_argument("Duplicate planar coordinates");
        points.emplace_back(coordinates(i, 0), coordinates(i, 1));
    }

    Adjacency sides;
    std::vector<std::array<int, 3>> triangles;
    triangles.reserve(count_f);
    std::vector<int> incidence(count_v, 0);
    for (int f = 0; f < count_f; ++f) {
        const auto& row = triangles.emplace_back(std::array<int, 3>{input(f, 0), input(f, 1), input(f, 2)});
        if (CGAL::orientation(points[row[0]], points[row[1]], points[row[2]]) != CGAL::LEFT_TURN)
            throw std::invalid_argument("Triangles must be nondegenerate and counterclockwise");
        for (int i = 0; i < 3; ++i) {
            ++incidence[row[i]];
            if (!sides.emplace(directed(row, i), Side{f, i}).second)
                throw std::invalid_argument("Inconsistent winding or nonmanifold triangle edge");
        }
    }
    for (const auto n : incidence)
        if (!n) throw std::invalid_argument("Isolated point in planar triangulation");

    std::vector<int> successor(count_v, -1), predecessor(count_v, -1);
    int boundary_size = 0, first = -1;
    std::vector<std::array<int, 3>> neighbors(count_f, {-1, -1, -1});
    for (const auto& [edge, side] : sides) {
        const auto back = sides.find(opposite(edge));
        if (back == sides.end()) {
            if (successor[edge.first] >= 0 || predecessor[edge.second] >= 0)
                throw std::invalid_argument("Nonmanifold boundary vertex");
            successor[edge.first] = edge.second;
            predecessor[edge.second] = edge.first;
            first = edge.first;
            ++boundary_size;
        } else {
            neighbors[side.face][side.slot] = back->second.face;
        }
    }
    // 一个简单外轮廓 + 所有面同向 + 定向拓扑圆盘保证平面嵌入，不允许洞、重叠面或交叉边。
    if (boundary_size < 3 || count_v - (static_cast<std::int64_t>(sides.size()) + boundary_size) / 2 + count_f != 1)
        throw std::invalid_argument("Expected a single triangulated disk");
    std::vector<bool> visited(count_f, false);
    std::vector<int> connected{0};
    visited[0] = true;
    for (std::size_t i = 0; i < connected.size(); ++i) {
        for (const int n : neighbors[connected[i]]) {
            if (n >= 0 && !visited[n]) {
                visited[n] = true;
                connected.push_back(n);
            }
        }
    }
    if (connected.size() != static_cast<std::size_t>(count_f))
        throw std::invalid_argument("Disconnected planar triangulation");
    std::vector<Point> outline;
    outline.reserve(boundary_size);
    int node = first;
    do {
        outline.push_back(points[node]);
        node = successor[node];
    } while (node >= 0 && node != first && static_cast<int>(outline.size()) < boundary_size);
    if (node != first || static_cast<int>(outline.size()) != boundary_size
        || !CGAL::is_simple_2(outline.begin(), outline.end(), K{})
        || CGAL::orientation_2(outline.begin(), outline.end(), K{}) != CGAL::COUNTERCLOCKWISE)
        throw std::invalid_argument("Expected one simple counterclockwise boundary");

    if (u > v) std::swap(u, v);
    const auto sa = sides.find({u, v}), sb = sides.find({v, u});
    if (sa == sides.end() || sb == sides.end())
        throw std::invalid_argument("Selected edge must be an existing interior edge");
    const int fa = sa->second.face, fb = sb->second.face, ia = sa->second.slot, ib = sb->second.slot;
    const int c = triangles[fa][ia], d = triangles[fb][ib];
    const auto cu = CGAL::orientation(points[c], points[d], points[u]);
    const auto cv = CGAL::orientation(points[c], points[d], points[v]);
    if (c == d || cu == CGAL::COLLINEAR || cv == CGAL::COLLINEAR || cu == cv
        || sides.contains({c, d}) || sides.contains({d, c}))
        throw std::invalid_argument("Selected edge has no strictly convex, flippable two-face neighborhood");

    // 以无穷点缝合外轮廓。面和点直接按调用方编号录入，未对点集重做剖分。
    Tds tds;
    tds.set_dimension(2);
    std::vector<Tds::Vertex_handle> vh;
    vh.reserve(count_v + 1);
    for (int i = 0; i <= count_v; ++i) {
        const auto x = tds.create_vertex();
        x->info() = i;
        vh.push_back(x);
    }
    std::vector<Tds::Face_handle> fh;
    fh.reserve(count_f + boundary_size);
    const auto create = [&](const std::array<int, 3>& row, int id) {
        const auto f = tds.create_face(vh[row[0]], vh[row[1]], vh[row[2]]);
        f->info() = id;
        for (const int j : row) vh[j]->set_face(f);
        fh.push_back(f);
    };
    for (int i = 0; i < count_f; ++i)
        create(triangles[i], i);
    for (const auto& [edge, side] : sides) {
        const auto back = sides.find(opposite(edge));
        if (back != sides.end())
            tds.set_adjacency(fh[side.face], side.slot, fh[back->second.face], back->second.slot);
    }
    node = first;
    const auto begin = static_cast<int>(fh.size());
    for (int i = 0; i < boundary_size; ++i) {
        const int next = successor[node];
        const auto side = sides.at({node, next});
        create({count_v, next, node}, -1);
        tds.set_adjacency(fh[side.face], side.slot, fh.back(), 0);
        ++incidence[node];
        ++incidence[next];
        node = next;
    }
    for (int i = 0; i < boundary_size; ++i)
        tds.set_adjacency(fh[begin + i], 2, fh[begin + (i + 1) % boundary_size], 1);

    // 每个顶点必须只有一圈邻面；避免把双扇/针点传入原生变更操作。
    incidence.push_back(boundary_size);
    for (int i = 0; i <= count_v; ++i) {
        const auto start = vh[i]->face();
        auto face = start;
        int seen = 0;
        do {
            if (!face->has_vertex(vh[i]))
                throw std::invalid_argument("Invalid vertex fan");
            face = face->neighbor(Tds::ccw(face->index(vh[i])));
            ++seen;
        } while (face != start && seen < incidence[i]);
        if (face != start || seen != incidence[i])
            throw std::invalid_argument("Nonmanifold vertex fan");
    }
    if (!tds.is_valid())
        throw std::runtime_error("Invalid native triangulation");
    tds.flip(fh[fa], ia);
    if (!tds.is_valid())
        throw std::runtime_error("CGAL flip returned invalid connectivity");
    Matrix faces = input, adjacency(count_f, 3);
    for (int i = 0; i < count_f; ++i) {
        if (i == fa || i == fb) {
            for (int j = 0; j < 3; ++j)
                faces(i, j) = fh[i]->vertex(j)->info();
            if (CGAL::orientation(points[faces(i, 0)], points[faces(i, 1)], points[faces(i, 2)]) != CGAL::LEFT_TURN)
                throw std::runtime_error("CGAL flip returned reversed triangles");
        }
        for (int j = 0; j < 3; ++j)
            adjacency(i, j) = fh[i]->neighbor(j)->info();
    }
    return {std::move(faces), std::move(adjacency), Eigen::Vector2i((std::min)(fa, fb), (std::max)(fa, fb)),
            Eigen::Vector2i((std::min)(c, d), (std::max)(c, d))};
}

} // namespace

NB_MODULE(_planar_edge_flip, m)
{
    m.def("flip_edge", &flip_edge, "vertices"_a, "faces"_a, "u"_a, "v"_a, nb::call_guard<nb::gil_scoped_release>());
}
