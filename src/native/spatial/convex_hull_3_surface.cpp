// 凸面图的拓扑预检、精确支持面验证和原生极值顶点。
#include "convex_hull_3_common.h"

#include <CGAL/boost/graph/helpers.h>
#include <CGAL/convexity_check_3.h>
#include <CGAL/extreme_point_3.h>
#include <set>
#include <stdexcept>
#include <vector>

namespace spatial_hull {
namespace {
Mesh read_surface(const Rows& rows, const Triangles& faces)
{
    const Sites unique(rows);
    if (unique.points.size() != static_cast<std::size_t>(rows.rows()) || rank(unique.points) != 3 ||
        faces.rows() < 4 || faces.cols() != 3 || faces.rows() > (std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected distinct vertices and a full-dimensional closed triangular surface");
    const auto points = read_points(rows);
    Mesh mesh;
    for (const auto& p : points) mesh.add_vertex(p);
    for (Eigen::Index i = 0; i < faces.rows(); ++i) {
        const int a = faces(i, 0), b = faces(i, 1), c = faces(i, 2);
        if (a < 0 || b < 0 || c < 0 || a >= rows.rows() || b >= rows.rows() || c >= rows.rows() ||
            a == b || b == c || c == a || CGAL::collinear(points[a], points[b], points[c]))
            throw std::invalid_argument("Invalid or degenerate convex surface face");
        using V = Mesh::Vertex_index;
        if (mesh.add_face(V(a), V(b), V(c)) == Mesh::null_face())
            throw std::invalid_argument("Expected consistently oriented manifold faces");
    }
    if (!CGAL::is_closed(mesh))
        throw std::invalid_argument("Expected a surface with no boundary");
    for (auto v : mesh.vertices())
        if (mesh.is_isolated(v))
            throw std::invalid_argument("Every supplied convex surface vertex must be used");
    std::vector<Mesh::Face_index> queue{*mesh.faces().begin()};
    std::set<Mesh::Face_index> visited{queue.front()};
    for (std::size_t i = 0; i < queue.size(); ++i) {
        for (auto h : CGAL::halfedges_around_face(mesh.halfedge(queue[i]), mesh)) {
            const auto n = mesh.face(mesh.opposite(h));
            if (visited.insert(n).second) queue.push_back(n);
        }
    }
    if (queue.size() != mesh.number_of_faces())
        throw std::invalid_argument("Expected one connected convex surface");
    return mesh;
}

bool has_supporting_faces(const Mesh& mesh)
{
    // 着色、拓扑或浮点法向不是凸性证据；每个有向面必须是精确支持面。
    for (auto f : mesh.faces()) {
        const auto h = mesh.halfedge(f), n = mesh.next(h);
        const auto& a = mesh.point(mesh.source(h));
        const auto& b = mesh.point(mesh.target(h));
        const auto& c = mesh.point(mesh.target(n));
        for (auto v : mesh.vertices())
            if (CGAL::orientation(a, b, c, mesh.point(v)) == CGAL::POSITIVE)
                return false;
    }
    return true;
}

bool is_strong(const Rows& rows, const Triangles& faces)
{
    const auto mesh = read_surface(rows, faces);
    return has_supporting_faces(mesh) && CGAL::is_strongly_convex_3(mesh, K());
}

Eigen::VectorXi support_vertices(const Rows& rows, const Triangles& faces, const Rows& directions)
{
    const Mesh mesh = checked_convex_surface(rows, faces);
    const auto queries = read_directions(directions);
    Eigen::VectorXi result(queries.size());
    for (std::size_t i = 0; i < queries.size(); ++i)
        result(i) = static_cast<int>(CGAL::extreme_vertex_3(mesh, queries[i]).idx());
    return result;
}
} // namespace

Mesh checked_convex_surface(const Rows& rows, const Triangles& faces)
{
    Mesh mesh = read_surface(rows, faces);
    if (!has_supporting_faces(mesh))
        throw std::invalid_argument("Expected a convex surface with outward face winding");
    return mesh;
}

void bind_surface(nb::module_& m)
{
    m.def("is_strongly_convex_surface", &is_strong, "points"_a, "faces"_a.noconvert(),
          nb::call_guard<nb::gil_scoped_release>());
    m.def("get_surface_support_indices", &support_vertices, "points"_a, "faces"_a.noconvert(),
          "directions"_a, nb::call_guard<nb::gil_scoped_release>());
}
} // namespace spatial_hull
