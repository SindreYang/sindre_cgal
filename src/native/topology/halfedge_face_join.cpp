// 原生 HalfedgeDS_decorator 合并指定共面相邻面，只删除两者共享的边。
#include "compas.h"

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/HalfedgeDS_decorator.h>
#include <CGAL/HalfedgeDS_list.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <CGAL/Polyhedron_incremental_builder_3.h>
#include <CGAL/Polyhedron_items_with_id_3.h>
#include <algorithm>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {

using K = CGAL::Exact_predicates_exact_constructions_kernel;
using Hds = CGAL::HalfedgeDS_list<K, CGAL::Polyhedron_items_with_id_3>;
using Decorator = CGAL::HalfedgeDS_decorator<Hds>;
using VRef = Eigen::Ref<const compas::RowMatrixXd>;
using IRef = Eigen::Ref<const Eigen::VectorXi>;
using Loop = std::vector<std::size_t>;
using Loops = std::vector<Loop>;

Loop canonical(Loop r)
{
    std::rotate(r.begin(), std::min_element(r.begin(), r.end()), r.end());
    return r;
}

std::size_t edge_slot(const Loop& r, std::size_t u, std::size_t v)
{
    for (std::size_t i = 0; i < r.size(); ++i)
        if (r[i] == u && r[(i + 1) % r.size()] == v) return i;
    return r.size();
}

void check_planar_union(const std::vector<K::Point_3>& xyz, const Loop& a, const Loop& b, const Loop& merged)
{
    const auto& p = xyz[a.front()];
    std::size_t second = 1;
    while (second < a.size() && xyz[a[second]] == p) ++second;
    if (second == a.size())
        throw std::invalid_argument("Selected face has no geometric extent");
    const auto& q = xyz[a[second]];
    auto normal = K::Vector_3(CGAL::NULL_VECTOR);
    for (const auto j : a) {
        normal = CGAL::cross_product(q - p, xyz[j] - p);
        if (normal != CGAL::NULL_VECTOR) break;
    }
    if (normal == CGAL::NULL_VECTOR)
        throw std::invalid_argument("Selected face is collinear");
    const auto u = normal.x() != 0 ? 0 : normal.y() != 0 ? 1 : 2;
    const auto project = [&](const Loop& ids) {
        CGAL::Polygon_2<K> poly;
        for (const auto j : ids) {
            const auto& x = xyz[j];
            if (normal * (x - p) != 0)
                throw std::invalid_argument("Selected faces are not exactly coplanar");
            poly.push_back(K::Point_2(x[(u + 1) % 3], x[(u + 2) % 3]));
        }
        if (!poly.is_simple())
            throw std::invalid_argument("Selected faces do not form a simple polygon across this edge");
        return poly.area();
    };
    const auto area_a = project(a), area_b = project(b), area_m = project(merged);
    if (area_a == 0 || area_b == 0 || area_a * area_b <= 0 || area_m != area_a + area_b)
        throw std::invalid_argument("Selected faces overlap or do not share a consistent planar winding");
}

auto join_faces(VRef vertices, IRef offsets, IRef ids, int u, int v)
{
    constexpr int limit = (std::numeric_limits<int>::max)();
    if (vertices.cols() != 3 || vertices.rows() > limit || !vertices.allFinite() || offsets.size() < 3
        || offsets.size() > limit || ids.size() > limit / 2 || offsets(0) != 0
        || offsets(offsets.size() - 1) != ids.size())
        throw std::invalid_argument("Expected finite vertices and packed polygon faces");
    if (u < 0 || v < 0 || u >= vertices.rows() || v >= vertices.rows() || u == v)
        throw std::invalid_argument("Invalid selected edge endpoints");

    Loops faces(offsets.size() - 1);
    std::vector<int> used(vertices.rows(), -1);
    std::size_t a = faces.size(), b = faces.size();
    {
        std::set<Loop> unique_faces;
        for (std::size_t f = 0; f < faces.size(); ++f) {
            const int begin = offsets(f), end = offsets(f + 1);
            if (begin < 0 || end < begin || end > ids.size() || end - begin < 3)
                throw std::invalid_argument("Invalid polygon offset or ring size");
            auto& ring = faces[f];
            for (int i = begin; i < end; ++i) {
                const int id = ids(i);
                if (id < 0 || id >= vertices.rows() || used[id] == static_cast<int>(f))
                    throw std::invalid_argument("Invalid or repeated polygon vertex");
                used[id] = static_cast<int>(f);
                ring.push_back(id);
            }
            auto key = canonical(ring);
            if (key[1] > key.back()) std::reverse(key.begin() + 1, key.end());
            if (!unique_faces.insert(std::move(key)).second)
                throw std::invalid_argument("Duplicate polygon face");
            if (edge_slot(ring, u, v) != ring.size()) {
                if (a != faces.size()) throw std::invalid_argument("Selected edge is nonmanifold");
                a = f;
            }
            if (edge_slot(ring, v, u) != ring.size()) {
                if (b != faces.size()) throw std::invalid_argument("Selected edge is nonmanifold");
                b = f;
            }
        }
    }
    if (a == faces.size() || b == faces.size() || a == b)
        throw std::invalid_argument("Selected edge must separate two distinct faces with opposite halfedges");
    if (std::find(used.begin(), used.end(), -1) != used.end()
        || !CGAL::Polygon_mesh_processing::is_polygon_soup_a_polygon_mesh(faces))
        throw std::invalid_argument("Expected a consistently wound manifold mesh without isolated vertices");
    if (a > b) {
        std::swap(a, b);
        std::swap(u, v);
    }

    Loop expected;
    expected.reserve(faces[a].size() + faces[b].size() - 2);
    const auto stitch = [&](const Loop& source, std::size_t x, std::size_t y) {
        const auto slot = edge_slot(source, x, y);
        for (std::size_t i = 1; i < source.size(); ++i)
            expected.push_back(source[(slot + i) % source.size()]);
    };
    stitch(faces[a], u, v);
    stitch(faces[b], v, u);
    if (std::set<std::size_t>(expected.begin(), expected.end()).size() != expected.size())
        throw std::invalid_argument("Joining these faces would repeat boundary vertices");
    expected = canonical(std::move(expected));

    std::vector<K::Point_3> xyz;
    xyz.reserve(vertices.rows());
    for (Eigen::Index i = 0; i < vertices.rows(); ++i)
        xyz.emplace_back(vertices(i, 0), vertices(i, 1), vertices(i, 2));
    check_planar_union(xyz, faces[a], faces[b], expected);

    Hds hds;
    {
        CGAL::Polyhedron_incremental_builder_3<Hds> builder(hds, false);
        builder.begin_surface(xyz.size(), faces.size(), 2 * ids.size());
        for (std::size_t i = 0; i < xyz.size(); ++i) builder.add_vertex(xyz[i])->id() = i;
        for (std::size_t f = 0; f < faces.size(); ++f) {
            builder.begin_facet()->id() = f;
            for (const auto j : faces[f]) builder.add_vertex_to_facet(j);
            builder.end_facet();
            if (builder.error()) {
                builder.rollback();
                throw std::invalid_argument("CGAL rejected the manifold connectivity");
            }
        }
        builder.end_surface();
        if (builder.error()) {
            builder.rollback();
            throw std::invalid_argument("CGAL could not close the halfedge topology");
        }
    }
    Decorator decorator(hds);
    if (!decorator.is_valid())
        throw std::runtime_error("Invalid CGAL halfedge topology");
    Hds::Halfedge_handle selected;
    for (auto h = hds.halfedges_begin(); h != hds.halfedges_end(); ++h) {
        if (h->vertex()->id() == static_cast<std::size_t>(v)
            && h->opposite()->vertex()->id() == static_cast<std::size_t>(u)) {
            selected = h;
            break;
        }
    }
    if (selected == Hds::Halfedge_handle() || selected->is_border() || selected->opposite()->is_border()
        || selected->face()->id() != a || selected->opposite()->face()->id() != b)
        throw std::runtime_error("CGAL halfedge does not match the selected face provenance");

    const auto halfedges_count = hds.size_of_halfedges();
    const auto joined = decorator.join_face(selected);
    if (!decorator.is_valid() || hds.size_of_halfedges() + 2 != halfedges_count
        || hds.size_of_faces() + 1 != faces.size() || hds.size_of_vertices() != xyz.size()
        || joined->face()->id() != a)
        throw std::runtime_error("CGAL join changed unrelated topology");
    Loop actual;
    auto h = joined;
    do {
        if (actual.size() == expected.size() || h->face()->id() != a)
            throw std::runtime_error("CGAL did not return the expected merged face ring");
        actual.push_back(h->vertex()->id());
        h = h->next();
    } while (h != joined);
    actual = canonical(std::move(actual));
    if (actual != expected)
        throw std::runtime_error("CGAL merged ring differs from the verified original outline");
    for (auto e = hds.halfedges_begin(); e != hds.halfedges_end(); ++e) {
        const auto x = e->vertex()->id(), y = e->opposite()->vertex()->id();
        if ((x == static_cast<std::size_t>(u) && y == static_cast<std::size_t>(v))
            || (x == static_cast<std::size_t>(v) && y == static_cast<std::size_t>(u)))
            throw std::runtime_error("CGAL did not delete the selected shared edge");
    }

    // 原生未修改面的绕序与源 ID 也必须保留，而非在 Python 中重拼。
    std::vector<bool> seen(faces.size(), false);
    for (auto facet = hds.faces_begin(); facet != hds.faces_end(); ++facet) {
        const auto id = facet->id();
        if (id >= faces.size() || id == b || seen[id])
            throw std::runtime_error("CGAL did not preserve source face ids");
        seen[id] = true;
        if (id == a) continue;
        const auto start = facet->halfedge();
        auto cursor = start;
        Loop unchanged;
        do {
            if (unchanged.size() == faces[id].size())
                throw std::runtime_error("CGAL changed an unrelated face ring");
            unchanged.push_back(cursor->vertex()->id());
            cursor = cursor->next();
        } while (cursor != start);
        if (canonical(std::move(unchanged)) != canonical(faces[id]))
            throw std::runtime_error("CGAL changed an unrelated face ring");
    }
    faces[a] = std::move(actual);
    Eigen::VectorXi new_offsets(faces.size()), new_ids(ids.size() - 2), source(faces.size() - 1);
    int row = 0, pos = 0;
    new_offsets(0) = 0;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        if (f == b) continue;
        source(row++) = static_cast<int>(f);
        for (const auto j : faces[f]) new_ids(pos++) = static_cast<int>(j);
        new_offsets(row) = pos;
    }
    return std::make_tuple(std::move(new_offsets), std::move(new_ids), std::move(source),
                           Eigen::Vector2i(static_cast<int>(a), static_cast<int>(b)));
}

} // namespace

NB_MODULE(_halfedge_face_join, m)
{
    m.def("join_faces", &join_faces, "vertices"_a, "face_offsets"_a, "face_vertices"_a, "u"_a, "v"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
