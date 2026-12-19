// CGAL 6.2.1 三条独立三维半空间接口：内部点、隐式对偶、显式对偶。
#include "convex_hull_3_common.h"

#include <CGAL/Convex_hull_3/dual/halfspace_intersection_3.h>
#include <CGAL/Convex_hull_3/dual/halfspace_intersection_interior_point_3.h>
#include <CGAL/Convex_hull_3/dual/halfspace_intersection_with_constructions_3.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/convex_hull_3.h>
#include <nanobind/stl/optional.h>
#include <array>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <utility>

namespace {
using namespace spatial_hull;
using Plane = K::Plane_3;
using Face = std::array<int, 3>;
using PlaneList = std::vector<Plane>;
using Row = Eigen::RowVector3d;
using Result = std::tuple<Rows, Triangles>;

PlaneList make_planes(const Rows& normals, const Eigen::VectorXd& offsets)
{
    if (normals.cols() != 3 || offsets.size() != normals.rows() ||
        normals.rows() >= (std::numeric_limits<int>::max)() ||
        !normals.allFinite() || !offsets.allFinite()) {
        throw std::invalid_argument("Expected finite (N,3) normals and (N,) offsets");
    }
    PlaneList planes;
    planes.reserve(normals.rows());
    for (Eigen::Index i = 0; i < normals.rows(); ++i) {
        if ((normals.row(i).array() == 0).all())
            throw std::invalid_argument("Halfspace normals must be nonzero");
        planes.emplace_back(normals(i, 0), normals(i, 1), normals(i, 2), -offsets(i));
    }
    return planes;
}

bool strictly_inside(const PlaneList& planes, const Point& p)
{
    return std::all_of(planes.begin(), planes.end(), [&](const Plane& plane) {
        return plane.has_on_negative_side(p);
    });
}

Row read_float_point(const Point& p)
{
    Row result(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()));
    if (!result.allFinite()) throw std::overflow_error("Halfspace coordinate is outside float64 range");
    if ((result(0) == 0 && p.x() != 0) || (result(1) == 0 && p.y() != 0) || (result(2) == 0 && p.z() != 0))
        throw std::overflow_error("Halfspace coordinate underflows float64");
    return result;
}

std::optional<Row> interior_point(const PlaneList& planes)
{
    if (planes.empty()) return std::nullopt;
    // 原生 LP 计算后返回二进制浮点坐标；在相同输入平面上重新精确验证。
    const auto point = CGAL::halfspace_intersection_interior_point_3(planes.begin(), planes.end());
    if (!point) return std::nullopt;
    const Row converted = read_float_point(*point);
    const Point p(converted(0), converted(1), converted(2));
    if (!strictly_inside(planes, p)) return std::nullopt;
    return converted;
}

std::optional<Row> get_interior_point(const Rows& normals, const Eigen::VectorXd& offsets)
{
    return interior_point(make_planes(normals, offsets));
}

bool has_trivial_recession_cone(const PlaneList& planes)
{
    // 多面体有界当且仅当原点严格位于法向凸包内部。
    const Point origin(CGAL::ORIGIN);
    std::set<Point, K::Less_xyz_3> set;
    for (const auto& plane : planes) set.emplace(plane.a(), plane.b(), plane.c());
    const Points normals(set.begin(), set.end());
    if (rank(normals) != 3) return false;
    Mesh mesh;
    CGAL::convex_hull_3(normals.begin(), normals.end(), mesh);
    if (mesh.number_of_faces() < 4 || !CGAL::is_closed(mesh)) return false;
    for (const auto f : mesh.faces()) {
        const auto h = mesh.halfedge(f);
        if (CGAL::orientation(mesh.point(mesh.source(h)), mesh.point(mesh.target(h)),
                              mesh.point(mesh.target(mesh.next(h))), origin) != CGAL::NEGATIVE) {
            return false;
        }
    }
    return true;
}

Result export_closed_surface(const Mesh& mesh, const Point& inside, const PlaneList& planes)
{
    const auto limit = static_cast<std::size_t>((std::numeric_limits<int>::max)());
    if (mesh.number_of_vertices() >= limit || mesh.number_of_faces() >= limit)
        throw std::overflow_error("Halfspace mesh exceeds int32 indices");
    if (mesh.number_of_vertices() < 4 || mesh.number_of_faces() < 4 ||
        !CGAL::is_closed(mesh) || !CGAL::is_valid_polygon_mesh(mesh)) {
        throw std::runtime_error("CGAL did not return a closed halfspace mesh");
    }

    // 对偶面若由多个共面三角片组成，会构造多个相同的原始顶点。
    // 仅合并精确相等的坐标；不会按浮点距离合并几何细节。
    Points exact, rounded;
    std::map<Point, int, K::Less_xyz_3> vertices;
    std::set<Point, K::Less_xyz_3> rounded_set;
    std::map<Mesh::Vertex_index, int> old_to_new;
    for (const auto v : mesh.vertices()) {
        const Point& p = mesh.point(v);
        const auto [it, inserted] = vertices.try_emplace(p, static_cast<int>(exact.size()));
        old_to_new.emplace(v, it->second);
        if (!inserted) continue;
        if (std::any_of(planes.begin(), planes.end(), [&](const Plane& plane) {
                return plane.has_on_positive_side(p);
            })) {
            throw std::runtime_error("CGAL returned an infeasible exact halfspace vertex");
        }
        const Row row = read_float_point(p);
        const Point q(row(0), row(1), row(2));
        if (!rounded_set.insert(q).second)
            throw std::overflow_error("Distinct halfspace vertices coincide at float64 precision");
        exact.push_back(p);
        rounded.push_back(q);
    }

    std::vector<Face> faces;
    Mesh welded;
    for (const auto& point : exact) welded.add_vertex(point);
    for (const auto f : mesh.faces()) {
        std::vector<int> ring;
        for (const auto v : CGAL::vertices_around_face(mesh.halfedge(f), mesh)) {
            const int id = old_to_new.at(v);
            if (ring.empty() || ring.back() != id) ring.push_back(id);
        }
        if (ring.size() > 1 && ring.front() == ring.back()) ring.pop_back();
        if (ring.size() < 3) continue;
        for (std::size_t i = 1; i + 1 < ring.size(); ++i) {
            const int a = ring[0], b = ring[i], c = ring[i + 1];
            if (CGAL::orientation(exact[a], exact[b], exact[c], inside) != CGAL::NEGATIVE)
                throw std::runtime_error("CGAL produced a degenerate or incorrectly wound halfspace face");
            if (CGAL::orientation(rounded[a], rounded[b], rounded[c], inside) != CGAL::NEGATIVE)
                throw std::overflow_error("Halfspace face is degenerate or inverted at float64 precision");
            if (welded.add_face(Mesh::Vertex_index(a), Mesh::Vertex_index(b), Mesh::Vertex_index(c)) ==
                Mesh::null_face()) {
                throw std::runtime_error("CGAL halfspace intersection yielded a nonmanifold output");
            }
            if (faces.size() >= limit - 1) throw std::overflow_error("Too many halfspace triangles");
            faces.push_back({a, b, c});
        }
    }
    if (exact.size() < 4 || faces.size() < 4 || !CGAL::is_closed(welded) ||
        !CGAL::is_valid_polygon_mesh(welded)) {
        throw std::runtime_error("CGAL did not produce a closed, nondegenerate halfspace surface");
    }
    for (const auto v : welded.vertices()) {
        if (welded.is_isolated(v)) throw std::runtime_error("CGAL halfspace mesh contains unused vertices");
    }

    Rows coordinates(exact.size(), 3);
    for (std::size_t i = 0; i < rounded.size(); ++i) coordinates.row(i) = read_float_point(rounded[i]);
    Triangles triangles(faces.size(), 3);
    for (std::size_t i = 0; i < faces.size(); ++i)
        triangles.row(i) << faces[i][0], faces[i][1], faces[i][2];
    return {std::move(coordinates), std::move(triangles)};
}

Result intersect(const Rows& normals, const Eigen::VectorXd& offsets,
                 const Rows& supplied, const std::string& method)
{
    if (method != "dual" && method != "explicit_dual")
        throw std::invalid_argument("Expected dual or explicit_dual");
    const PlaneList planes = make_planes(normals, offsets);
    if (supplied.cols() != 3 || supplied.rows() > 1 || !supplied.allFinite())
        throw std::invalid_argument("Expected a finite three-dimensional interior point");
    if (!has_trivial_recession_cone(planes))
        throw std::invalid_argument("Expected a bounded, full-dimensional halfspace intersection");
    const std::optional<Row> inner = supplied.rows() == 1
        ? std::optional<Row>(Row(supplied.row(0))) : interior_point(planes);
    if (!inner) throw std::invalid_argument("CGAL did not find a strict interior point");
    const Point point((*inner)(0), (*inner)(1), (*inner)(2));
    if (!strictly_inside(planes, point))
        throw std::invalid_argument("Interior point does not strictly satisfy all halfspaces");
    const auto orig = std::make_optional(point);

    Mesh mesh;
    if (method == "dual")
        CGAL::halfspace_intersection_3(planes.begin(), planes.end(), mesh, orig);
    else
        CGAL::halfspace_intersection_with_constructions_3(planes.begin(), planes.end(), mesh, orig);
    return export_closed_surface(mesh, point, planes);
}
}

NB_MODULE(_halfspace_intersection_3, m)
{
    m.def("interior_point", &get_interior_point, "normals"_a, "offsets"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("intersect", &intersect, "normals"_a, "offsets"_a, "interior"_a,
          "method"_a, nb::call_guard<nb::gil_scoped_release>());
}
