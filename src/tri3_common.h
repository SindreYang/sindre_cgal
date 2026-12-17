// CGAL 6.2.1 三维剖分共用原始站点号、原生实体及数值转换。
#pragma once
#include "compas.h"

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Object.h>
#include <CGAL/Triangulation_3.h>
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

namespace tri3 {
using K = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = K::Point_3;
using Row = Eigen::RowVector3d;
using Rows = compas::RowMatrixXd;
using Indices = Eigen::VectorXi;
using Matrix = compas::RowMatrixXi;
using Location = std::tuple<std::string, Indices>;
using Dual = std::tuple<std::string, Rows>;
using Conflicts = std::tuple<Matrix, Matrix, Matrix>;

inline Point point(const Row& row)
{
    if (!row.allFinite()) throw std::invalid_argument("Expected finite XYZ coordinates");
    return Point(row(0), row(1), row(2));
}

inline void check_rows(const Rows& rows)
{
    if (rows.cols() != 3 || !rows.allFinite() || rows.rows() >= (std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite (N,3) points with int32 IDs");
}

template<class X, class Y, class Z>
Row rounded(const X& x, const Y& y, const Z& z)
{
    Row row(CGAL::to_double(x), CGAL::to_double(y), CGAL::to_double(z));
    if (!row.allFinite() || (row(0) == 0 && x != 0) || (row(1) == 0 && y != 0) || (row(2) == 0 && z != 0))
        throw std::overflow_error("Dual coordinate is outside float64 range");
    return row;
}

inline Row rounded(const Point& p) { return rounded(p.x(), p.y(), p.z()); }

inline int checked_id(int id)
{
    if (id == (std::numeric_limits<int>::max)())
        throw std::overflow_error("No more int32 triangulation IDs");
    return id;
}

template<class Tr>
int id(const Tr& tr, typename Tr::Vertex_handle v)
{
    if (v == typename Tr::Vertex_handle{}) throw std::runtime_error("Null CGAL vertex handle");
    return tr.is_infinite(v) ? -1 : v->info();
}

template<class Tr>
std::array<int, 4> cell_ids(const Tr& tr, typename Tr::Cell_handle c)
{
    std::array<int, 4> out{-1, -1, -1, -1};
    for (int i = 0; i <= tr.dimension(); ++i) out[i] = id(tr, c->vertex(i));
    return out;
}

template<class Tr>
std::array<int, 3> facet_ids(const Tr& tr, const typename Tr::Facet& facet)
{
    std::array<int, 3> out{-1, -1, -1};
    int j = 0;
    for (int i = 0; i <= tr.dimension(); ++i)
        if (i != facet.second) out[j++] = id(tr, facet.first->vertex(i));
    return out;
}

template<std::size_t N>
Matrix matrix(const std::vector<std::array<int, N>>& rows)
{
    Matrix out(rows.size(), N);
    for (std::size_t i = 0; i < rows.size(); ++i)
        for (std::size_t j = 0; j < N; ++j) out(i, j) = rows[i][j];
    return out;
}

template<class Tr>
Matrix finite_cells(const Tr& tr)
{
    std::vector<std::array<int, 4>> rows;
    if (tr.dimension() == 3)
        for (auto c : tr.finite_cell_handles()) rows.push_back(cell_ids(tr, c));
    return matrix(rows);
}

template<class Tr>
Location location(const Tr& tr, typename Tr::Locate_type type, typename Tr::Cell_handle c, int i, int j)
{
    if (type == Tr::VERTEX) {
        Indices ids(1);
        ids(0) = id(tr, c->vertex(i));
        return {"vertex", std::move(ids)};
    }
    if (type == Tr::EDGE) {
        Indices ids(2);
        ids << id(tr, c->vertex(i)), id(tr, c->vertex(j));
        return {"edge", std::move(ids)};
    }
    if (type == Tr::FACET) {
        const auto f = facet_ids(tr, typename Tr::Facet(c, i));
        Indices ids(3);
        ids << f[0], f[1], f[2];
        return {"facet", std::move(ids)};
    }
    if (type == Tr::CELL) {
        const auto cell = cell_ids(tr, c);
        Indices ids(4);
        ids << cell[0], cell[1], cell[2], cell[3];
        return {"cell", std::move(ids)};
    }
    if (type == Tr::OUTSIDE_CONVEX_HULL) return {"outside_convex_hull", Indices(0)};
    return {"outside_affine_hull", Indices(0)};
}

template<class Tr>
Location locate(const Tr& tr, const Point& p)
{
    typename Tr::Locate_type kind;
    int i = -1, j = -1;
    const auto c = tr.locate(p, kind, i, j);
    return location(tr, kind, c, i, j);
}

template<class Tr>
typename Tr::Vertex_handle vertex_for(const std::map<int, typename Tr::Vertex_handle>& vertices, int index)
{
    const auto it = vertices.find(index);
    if (it == vertices.end()) throw std::invalid_argument("Unknown or non-visible triangulation vertex ID");
    return it->second;
}

template<class Tr, class Ids>
typename Tr::Cell_handle cell_for(const Tr& tr, const std::map<int, typename Tr::Vertex_handle>& vertices, const Ids& ids)
{
    if (tr.dimension() != 3) throw std::invalid_argument("A finite tetrahedron requires a 3D triangulation");
    std::array<typename Tr::Vertex_handle, 4> v;
    for (int i = 0; i < 4; ++i) {
        v[i] = vertex_for<Tr>(vertices, ids(i));
        for (int j = 0; j < i; ++j)
            if (v[i] == v[j]) throw std::invalid_argument("Tetrahedron requires distinct IDs");
    }
    typename Tr::Cell_handle c;
    if (!tr.is_cell(v[0], v[1], v[2], v[3], c)) throw std::invalid_argument("IDs are not a finite tetrahedron");
    return c;
}

template<class Tr, class Ids>
typename Tr::Facet facet_for(const Tr& tr, const std::map<int, typename Tr::Vertex_handle>& vertices, const Ids& ids)
{
    if (tr.dimension() < 2) throw std::invalid_argument("A finite facet requires dimension >= 2");
    const auto u = vertex_for<Tr>(vertices, ids(0)), v = vertex_for<Tr>(vertices, ids(1)),
               w = vertex_for<Tr>(vertices, ids(2));
    if (u == v || u == w || v == w) throw std::invalid_argument("Facet requires distinct IDs");
    typename Tr::Cell_handle c;
    int i = -1, j = -1, k = -1;
    if (!tr.is_facet(u, v, w, c, i, j, k)) throw std::invalid_argument("IDs are not a finite facet");
    return {c, tr.dimension() == 2 ? 3 : 6 - i - j - k};
}

inline Dual pack_dual(const CGAL::Object& object)
{
    if (const auto* p = CGAL::object_cast<Point>(&object)) {
        Rows out(1, 3);
        out.row(0) = rounded(*p);
        return {"point", std::move(out)};
    }
    if (const auto* s = CGAL::object_cast<K::Segment_3>(&object)) {
        Rows out(2, 3);
        out.row(0) = rounded(s->source());
        out.row(1) = rounded(s->target());
        if (s->source() != s->target() && (out.row(0).array() == out.row(1).array()).all())
            throw std::overflow_error("Distinct dual endpoints coincide at float64 precision");
        return {"segment", std::move(out)};
    }
    if (const auto* ray = CGAL::object_cast<K::Ray_3>(&object)) {
        const auto d = ray->to_vector();
        // 缩放不改变射线；避免直接输出过大或过小的方向。
        const K::FT scale = (std::max)({CGAL::abs(d.x()), CGAL::abs(d.y()), CGAL::abs(d.z())});
        if (scale == 0) throw std::runtime_error("CGAL returned a ray with no direction");
        Rows out(2, 3);
        out.row(0) = rounded(ray->source());
        out.row(1) = rounded(d.x() / scale, d.y() / scale, d.z() / scale);
        return {"ray", std::move(out)};
    }
    throw std::runtime_error("Unexpected CGAL facet dual type");
}

template<class Tr, class P>
Conflicts conflicts(const Tr& tr, const P& query, typename Tr::Cell_handle seed)
{
    std::vector<typename Tr::Cell_handle> cells;
    std::vector<typename Tr::Facet> boundary, internal;
    tr.find_conflicts(query, seed, std::back_inserter(boundary),
                      std::back_inserter(cells), std::back_inserter(internal));
    std::vector<std::array<int, 4>> out_cells;
    std::vector<std::array<int, 3>> out_boundary, out_internal;
    for (const auto& c : cells) out_cells.push_back(cell_ids(tr, c));
    for (const auto& f : boundary) out_boundary.push_back(facet_ids(tr, f));
    for (const auto& f : internal) out_internal.push_back(facet_ids(tr, f));
    return {matrix(out_cells), matrix(out_boundary), matrix(out_internal)};
}

// 无权剖分的唯一坐标和单调编号，原生拓扑由派生类调用。
template<class Tr>
class IndexedUnweighted
{
protected:
    Tr tr_;
    std::map<int, typename Tr::Vertex_handle> vertices_;
    std::map<Point, int, K::Less_xyz_3> ids_;
    int next_id_ = 0;

    int add(const Point& p, typename Tr::Vertex_handle v)
    {
        const int idx = checked_id(next_id_);
        v->info() = idx;
        vertices_.emplace(idx, v);
        ids_.emplace(p, idx);
        ++next_id_;
        return idx;
    }

    int insert_native(const Point& p)
    {
        const auto it = ids_.find(p);
        if (it != ids_.end()) return it->second;
        checked_id(next_id_);
        return add(p, tr_.insert(p));
    }

    explicit IndexedUnweighted(const Rows& rows)
    {
        check_rows(rows);
        for (Eigen::Index i = 0; i < rows.rows(); ++i)
            if (insert_native(point(rows.row(i))) != i)
                throw std::invalid_argument("Duplicate triangulation input points");
    }

public:
    int get_dimension() const { return tr_.dimension(); }
    Matrix get_finite_cells() const { return finite_cells(tr_); }
};
} // namespace tri3
