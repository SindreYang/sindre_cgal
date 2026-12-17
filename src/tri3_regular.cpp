// 原生三维正则剖分的隐藏站点、更新、幂侧与 Laguerre 对偶查询。
#include "tri3_common.h"
#include <CGAL/Regular_triangulation_3.h>
#include <nanobind/stl/optional.h>
#include <optional>

namespace {
using namespace tri3;
using Weighted = K::Weighted_point_3;
using Vb = CGAL::Regular_triangulation_vertex_base_3<K>;
using Vertex = CGAL::Triangulation_vertex_base_with_info_3<int, K, Vb>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, CGAL::Regular_triangulation_cell_base_3<K>>;
using Tr = CGAL::Regular_triangulation_3<K, Tds>;
using Key = std::pair<Point, K::FT>;

struct KeyLess {
    bool operator()(const Key& a, const Key& b) const
    {
        const K::Less_xyz_3 less;
        return less(a.first, b.first) || (!less(b.first, a.first) && a.second < b.second);
    }
};

Key key(const Weighted& p) { return {p.point(), p.weight()}; }

Weighted weighted(const Row& row, double weight)
{
    if (!std::isfinite(weight)) throw std::invalid_argument("Expected a finite power weight");
    return {point(row), K::FT(weight)};
}

class RegularTriangulation
{
    Tr tr_;
    std::map<Key, int, KeyLess> ids_;
    std::map<int, Tr::Vertex_handle> visible_;
    int next_id_ = 0;

    int add(const Weighted& p)
    {
        const auto k = key(p);
        const auto found = ids_.find(k);
        if (found != ids_.end()) return found->second;
        const int idx = checked_id(next_id_);
        tr_.insert(p);
        ids_.emplace(k, idx);
        ++next_id_;
        return idx;
    }

    void assign_visible_ids()
    {
        visible_.clear();
        // CGAL 恢复隐藏点后可能更换句柄，按精确 XYZ 和权重重新绑定原 ID。
        for (const auto& v : tr_.finite_vertex_handles()) {
            const auto it = ids_.find(key(v->point()));
            if (it == ids_.end()) throw std::runtime_error("CGAL returned an unknown regular site");
            v->info() = it->second;
            if (!visible_.emplace(v->info(), v).second)
                throw std::runtime_error("CGAL repeated a visible regular site");
        }
    }

public:
    RegularTriangulation(const Rows& rows, const Eigen::VectorXd& weights)
    {
        check_rows(rows);
        if (weights.size() != rows.rows() || !weights.allFinite())
            throw std::invalid_argument("Expected one finite weight per point");
        for (Eigen::Index i = 0; i < rows.rows(); ++i) {
            if (add(weighted(rows.row(i), weights(i))) != i)
                throw std::invalid_argument("Duplicate weighted point (same XYZ and weight)");
        }
        assign_visible_ids();
    }

    int get_dimension() const { return tr_.dimension(); }
    Matrix get_finite_cells() const { return finite_cells(tr_); }

    Indices get_hidden_vertices() const
    {
        Indices hidden(ids_.size() - visible_.size());
        Eigen::Index i = 0;
        for (const auto& [k, idx] : ids_)
            if (!visible_.contains(idx)) hidden(i++) = idx;
        if (i > 1) std::sort(hidden.data(), hidden.data() + i);
        return hidden;
    }

    int insert(const Row& row, double weight)
    {
        const int idx = add(weighted(row, weight));
        assign_visible_ids();
        return idx;
    }

    void remove(int index)
    {
        const auto v = vertex_for<Tr>(visible_, index);
        const auto k = key(v->point());
        tr_.remove(v);
        ids_.erase(k);
        assign_visible_ids();
    }

    std::optional<int> get_nearest_power_vertex(const Row& row) const
    {
        const auto p = point(row);
        if (visible_.empty()) return std::nullopt;
        return id(tr_, tr_.nearest_power_vertex(p));
    }

    int get_power_sphere_side(const Eigen::RowVector4i& ids, const Row& row, double weight) const
    {
        return static_cast<int>(tr_.side_of_power_sphere(cell_for(tr_, visible_, ids), weighted(row, weight), false));
    }

    int get_power_circle_side(const Eigen::RowVector3i& ids, const Row& row, double weight) const
    {
        const auto f = facet_for(tr_, visible_, ids);
        const auto p = weighted(row, weight);
        if (!CGAL::coplanar(vertex_for<Tr>(visible_, ids(0))->point().point(),
                            vertex_for<Tr>(visible_, ids(1))->point().point(),
                            vertex_for<Tr>(visible_, ids(2))->point().point(), p.point())) {
            throw std::invalid_argument("Point and facet must be coplanar");
        }
        return static_cast<int>(tr_.side_of_power_circle(f.first, f.second, p, false));
    }

    int get_power_segment_side(int a, int b, const Row& row, double weight) const
    {
        if (tr_.dimension() != 1 || a == b)
            throw std::invalid_argument("Power segment requires two distinct finite IDs and dimension 1");
        const auto u = vertex_for<Tr>(visible_, a), v = vertex_for<Tr>(visible_, b);
        const auto p = weighted(row, weight);
        if (!CGAL::collinear(u->point().point(), v->point().point(), p.point()))
            throw std::invalid_argument("Point and edge must be collinear");
        // 6.2.1 通用 is_edge 在一维的线程安全 incident_cells 分支返回空；
        // 原生 incident_edges_1d 正确枚举现有的至多两个邻边。
        std::array<Tr::Edge, 2> local{};
        const auto end = tr_.incident_edges(u, local.begin());
        for (auto it = local.begin(); it != end; ++it) {
            const auto first = it->first->vertex(it->second), second = it->first->vertex(it->third);
            if ((first == u && second == v) || (first == v && second == u))
                return static_cast<int>(tr_.side_of_power_segment(it->first, p, false));
        }
        throw std::invalid_argument("IDs are not a finite adjacent edge");
    }

    Conflicts get_conflicts(const Row& row, double weight) const
    {
        if (tr_.dimension() < 2) throw std::invalid_argument("Conflict query requires dimension >= 2");
        const auto p = weighted(row, weight);
        if (ids_.contains(key(p))) throw std::invalid_argument("Conflict query must not repeat an existing weighted site");
        Tr::Locate_type kind;
        int i = -1, j = -1;
        const auto c = tr_.locate(p, kind, i, j);
        if (kind == Tr::OUTSIDE_AFFINE_HULL)
            throw std::invalid_argument("Query must lie within the affine hull");
        return conflicts(tr_, p, c);
    }

    Row get_dual_cell(const Eigen::RowVector4i& ids) const
    {
        return rounded(tr_.dual(cell_for(tr_, visible_, ids)));
    }

    Dual get_dual_facet(const Eigen::RowVector3i& ids) const
    {
        return pack_dual(tr_.dual(facet_for(tr_, visible_, ids)));
    }
};
}

NB_MODULE(_tri3_regular, m)
{
    nb::class_<RegularTriangulation>(m, "RegularTriangulation3")
        .def(nb::init<const Rows&, const Eigen::VectorXd&>(), "points"_a, "weights"_a)
        .def("get_dimension", &RegularTriangulation::get_dimension)
        .def("get_finite_cells", &RegularTriangulation::get_finite_cells)
        .def("get_hidden_vertices", &RegularTriangulation::get_hidden_vertices)
        .def("insert", &RegularTriangulation::insert, "point"_a, "weight"_a)
        .def("remove", &RegularTriangulation::remove, "vertex_id"_a)
        .def("get_nearest_power_vertex", &RegularTriangulation::get_nearest_power_vertex, "point"_a)
        .def("get_power_sphere_side", &RegularTriangulation::get_power_sphere_side, "cell"_a, "point"_a, "weight"_a)
        .def("get_power_circle_side", &RegularTriangulation::get_power_circle_side, "facet"_a, "point"_a, "weight"_a)
        .def("get_power_segment_side", &RegularTriangulation::get_power_segment_side, "first"_a, "second"_a, "point"_a, "weight"_a)
        .def("get_conflicts", &RegularTriangulation::get_conflicts, "point"_a, "weight"_a)
        .def("get_dual_cell", &RegularTriangulation::get_dual_cell, "cell"_a)
        .def("get_dual_facet", &RegularTriangulation::get_dual_facet, "facet"_a);
}
