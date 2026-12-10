// CGAL Surface_mesh 多边形面环、有向半边及顶点扇区的原始索引查询。
#include "compas.h"

#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <algorithm>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {

using Mesh = compas::Mesh;
using VRef = Eigen::Ref<const compas::RowMatrixXd>;
using IRef = Eigen::Ref<const Eigen::VectorXi>;
using IntVector = Eigen::VectorXi;
using IntTable = compas::RowMatrixXi;

std::tuple<IntTable, IntVector, IntVector, IntVector>
get_connectivity(VRef v, IRef face_offsets, IRef face_vertices)
{
    constexpr int limit = (std::numeric_limits<int>::max)();
    if (v.cols() != 3 || v.rows() > limit || !v.allFinite())
        throw std::invalid_argument("Expected finite Nx3 vertices");
    if (face_offsets.size() == 0 || face_offsets.size() > limit || face_vertices.size() > limit / 2
        || face_offsets(0) != 0 || face_offsets(face_offsets.size() - 1) != face_vertices.size())
        throw std::invalid_argument("Invalid packed face offsets or halfedge capacity");

    const int face_count = static_cast<int>(face_offsets.size() - 1);
    std::vector<std::vector<std::size_t>> rings;
    rings.reserve(face_count);
    std::vector<int> last_face(v.rows(), -1);
    {
        std::set<std::vector<std::size_t>> unique;
        for (int f = 0; f < face_count; ++f) {
            const int begin = face_offsets(f), end = face_offsets(f + 1);
            if (begin < 0 || end > face_vertices.size() || end < begin || end - begin < 3)
                throw std::invalid_argument("Face offsets must delimit rings of at least three vertices");
            auto& ring = rings.emplace_back();
            ring.reserve(end - begin);
            for (int j = begin; j < end; ++j) {
                const int id = face_vertices(j);
                if (id < 0 || id >= v.rows())
                    throw std::invalid_argument("Face vertex index out of range");
                if (last_face[id] == f)
                    throw std::invalid_argument("Face ring repeats a vertex");
                last_face[id] = f;
                ring.push_back(static_cast<std::size_t>(id));
            }
            // 旋转及反向同一索引环均视为重复面；不比较坐标，不焊接。
            auto key = ring;
            const auto minimum = std::min_element(key.begin(), key.end());
            std::rotate(key.begin(), minimum, key.end());
            if (key[1] > key.back())
                std::reverse(key.begin() + 1, key.end());
            if (!unique.insert(std::move(key)).second)
                throw std::invalid_argument("Duplicate polygon face ring");
        }
    }

    // 原生无修改预检：共享边须反向，要求每条边及每个顶点都是流形。
    if (!rings.empty() && !CGAL::Polygon_mesh_processing::is_polygon_soup_a_polygon_mesh(rings))
        throw std::invalid_argument("Expected consistent polygon winding and manifold edges and vertices");

    Mesh mesh;
    mesh.reserve(v.rows(), face_vertices.size(), face_count);
    for (Eigen::Index i = 0; i < v.rows(); ++i)
        mesh.add_vertex(compas::Point(v(i, 0), v(i, 1), v(i, 2)));
    std::vector<Mesh::Vertex_index> native_ring;
    for (int f = 0; f < face_count; ++f) {
        native_ring.clear();
        for (const auto id : rings[f])
            native_ring.emplace_back(static_cast<Mesh::size_type>(id));
        const auto added = mesh.add_face(native_ring);
        if (added == Mesh::null_face() || added.idx() != static_cast<Mesh::size_type>(f))
            throw std::runtime_error("CGAL rejected a face after topology validation");
    }

    IntTable halfedges(mesh.number_of_halfedges(), 6);
    IntVector vertex_counts = IntVector::Zero(v.rows());
    for (const auto h : mesh.halfedges()) {
        const auto face = mesh.face(h);
        halfedges.row(h.idx()) << static_cast<int>(mesh.source(h).idx()), static_cast<int>(mesh.target(h).idx()),
            static_cast<int>(mesh.opposite(h).idx()), static_cast<int>(mesh.next(h).idx()),
            static_cast<int>(mesh.prev(h).idx()), face == Mesh::null_face() ? -1 : static_cast<int>(face.idx());
        ++vertex_counts(mesh.source(h).idx());
    }

    IntVector face_halfedges(face_vertices.size());
    for (const auto f : mesh.faces()) {
        auto h = mesh.halfedge(f);
        const int begin = face_offsets(f.idx()), end = face_offsets(f.idx() + 1);
        int steps = 0;
        while (halfedges(h.idx(), 0) != face_vertices(begin) && steps++ < end - begin)
            h = mesh.next(h);
        const auto first = h;
        for (int i = begin; i < end; ++i, h = mesh.next(h)) {
            if (halfedges(h.idx(), 0) != face_vertices(i)
                || halfedges(h.idx(), 1) != face_vertices(i + 1 == end ? begin : i + 1)
                || halfedges(h.idx(), 5) != static_cast<int>(f.idx()))
                throw std::runtime_error("CGAL changed the input face winding or provenance");
            face_halfedges(i) = static_cast<int>(h.idx());
        }
        if (h != first)
            throw std::runtime_error("CGAL returned a nonclosing face ring");
    }

    IntVector vertex_offsets(v.rows() + 1), vertex_halfedges(mesh.number_of_halfedges());
    vertex_offsets(0) = 0;
    for (const auto u : mesh.vertices()) {
        const auto index = u.idx();
        vertex_offsets(index + 1) = vertex_offsets(index) + vertex_counts(index);
        if (vertex_counts(index) == 0)
            continue;
        auto h = mesh.opposite(mesh.halfedge(u));
        const auto first = h;
        int boundary_count = 0;
        for (int i = vertex_offsets(index); i < vertex_offsets(index + 1); ++i, h = mesh.next_around_source(h)) {
            if (halfedges(h.idx(), 0) != static_cast<int>(index)
                || (h == first && i != vertex_offsets(index)))
                throw std::runtime_error("CGAL returned disconnected vertex fans");
            boundary_count += mesh.is_border(h);
            vertex_halfedges(i) = static_cast<int>(h.idx());
        }
        if (h != first || boundary_count > 1)
            throw std::runtime_error("CGAL returned invalid vertex fan or boundary");
    }
    return {std::move(halfedges), std::move(face_halfedges),
            std::move(vertex_offsets), std::move(vertex_halfedges)};
}

} // namespace

NB_MODULE(_polygon_mesh_connectivity, m)
{
    m.def("get_connectivity", &get_connectivity, "vertices"_a, "face_offsets"_a, "face_vertices"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
