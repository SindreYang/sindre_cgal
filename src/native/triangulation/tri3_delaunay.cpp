// 原生有状态三维 Delaunay 编辑、最近点、冲突腔和 Voronoi 对偶查询。
#include "tri3_common.h"
#include <CGAL/Delaunay_triangulation_3.h>
#include <nanobind/stl/optional.h>
#include <optional>

namespace {
using namespace tri3;
using Vertex = CGAL::Triangulation_vertex_base_with_info_3<int, K>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, CGAL::Delaunay_triangulation_cell_base_3<K>>;
using Tr = CGAL::Delaunay_triangulation_3<K, Tds>;

class DelaunayTriangulation : public IndexedUnweighted<Tr>
{
public:
    explicit DelaunayTriangulation(const Rows& rows) : IndexedUnweighted(rows) {}

    int insert(const Row& row) { return insert_native(point(row)); }

    void remove(int index)
    {
        const auto v = vertex_for<Tr>(vertices_, index);
        const Point old = v->point();
        tr_.remove(v);
        ids_.erase(old);
        vertices_.erase(index);
    }

    void move(int index, const Row& row)
    {
        const auto v = vertex_for<Tr>(vertices_, index);
        const Point p = point(row), old = v->point();
        if (p == old) return;
        if (ids_.contains(p)) throw std::invalid_argument("Move would collide with another vertex");
        const auto moved = tr_.move_if_no_collision(v, p);
        moved->info() = index;
        vertices_.at(index) = moved;
        ids_.erase(old);
        ids_.emplace(p, index);
    }

    std::optional<int> get_nearest_vertex(const Row& row) const
    {
        const auto p = point(row);
        if (vertices_.empty()) return std::nullopt;
        return id(tr_, tr_.nearest_vertex(p));
    }

    int get_circumsphere_side(const Eigen::RowVector4i& ids, const Row& row) const
    {
        const auto c = cell_for(tr_, vertices_, ids);
        return static_cast<int>(tr_.side_of_sphere(c, point(row), false));
    }

    int get_circumcircle_side(const Eigen::RowVector3i& ids, const Row& row) const
    {
        const auto f = facet_for(tr_, vertices_, ids);
        const auto p = point(row);
        if (!CGAL::coplanar(vertex_for<Tr>(vertices_, ids(0))->point(),
                            vertex_for<Tr>(vertices_, ids(1))->point(),
                            vertex_for<Tr>(vertices_, ids(2))->point(), p)) {
            throw std::invalid_argument("Point and facet must be coplanar");
        }
        return static_cast<int>(tr_.side_of_circle(f, p, false));
    }

    Conflicts get_conflicts(const Row& row) const
    {
        if (tr_.dimension() < 2) throw std::invalid_argument("Conflict query requires dimension >= 2");
        const auto p = point(row);
        if (ids_.contains(p)) throw std::invalid_argument("Conflict query must not repeat an existing site");
        Tr::Locate_type kind;
        int i = -1, j = -1;
        const auto c = tr_.locate(p, kind, i, j);
        if (kind == Tr::OUTSIDE_AFFINE_HULL)
            throw std::invalid_argument("Query must lie within the affine hull");
        return conflicts(tr_, p, c);
    }

    Row get_dual_cell(const Eigen::RowVector4i& ids) const
    {
        return rounded(tr_.dual(cell_for(tr_, vertices_, ids)));
    }

    Dual get_dual_facet(const Eigen::RowVector3i& ids) const
    {
        return pack_dual(tr_.dual(facet_for(tr_, vertices_, ids)));
    }
};
}

NB_MODULE(_tri3_delaunay, m)
{
    nb::class_<DelaunayTriangulation>(m, "DelaunayTriangulation3")
        .def(nb::init<const Rows&>(), "points"_a)
        .def("get_dimension", [](const DelaunayTriangulation& s) { return s.get_dimension(); })
        .def("get_finite_cells", [](const DelaunayTriangulation& s) { return s.get_finite_cells(); })
        .def("insert", &DelaunayTriangulation::insert, "point"_a)
        .def("remove", &DelaunayTriangulation::remove, "vertex_id"_a)
        .def("move", &DelaunayTriangulation::move, "vertex_id"_a, "point"_a)
        .def("get_nearest_vertex", &DelaunayTriangulation::get_nearest_vertex, "point"_a)
        .def("get_circumsphere_side", &DelaunayTriangulation::get_circumsphere_side, "cell"_a, "point"_a)
        .def("get_circumcircle_side", &DelaunayTriangulation::get_circumcircle_side, "facet"_a, "point"_a)
        .def("get_conflicts", &DelaunayTriangulation::get_conflicts, "point"_a)
        .def("get_dual_cell", &DelaunayTriangulation::get_dual_cell, "cell"_a)
        .def("get_dual_facet", &DelaunayTriangulation::get_dual_facet, "facet"_a);
}
