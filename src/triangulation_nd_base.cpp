// 普通 CGAL 动态维剖分：真实低秩空间、原生定位及受验证的各插入路径。
#include "triangulation_nd_common.h"

namespace {
using namespace tri_nd;
using Tr = CGAL::Triangulation<K>;

class Plain : public State<Tr>
{
    Point point(const Key& coords) const { return Point(coords.begin(), coords.end()); }

public:
    explicit Plain(const Rows& rows) : State(rows)
    {
        for (Eigen::Index i = 0; i < rows.rows(); ++i)
            if (insert(rows.row(i)) != i) throw std::invalid_argument("Duplicate triangulation input sites");
    }

    int insert(const Row& row)
    {
        const Key k = key(row, ambient_);
        const auto existing = sites_.find(k);
        if (existing != sites_.end()) return existing->second;
        new_id(next_id_);
        return record_unweighted(k, tr_.insert(point(k)));
    }

    Ids get_containing_cell(const Row& row) const
    {
        return cell_indices(tr_.locate(point(key(row, ambient_))));
    }

    Location get_location(const Row& row) const { return get_location_for(point(key(row, ambient_))); }

    int insert_in_simplex(const Row& row, const Ids& ids)
    {
        const Key k = key(row, ambient_);
        const auto p = point(k);
        const auto q = locate(p);
        if (q.kind != Tr::IN_FACE && q.kind != Tr::IN_FACET && q.kind != Tr::IN_FULL_CELL)
            throw std::invalid_argument("Site is not in the relative interior of a simplex");
        Ids now = simplex_indices(q);
        if (now.size() != ids.size()) throw std::invalid_argument("Site is not in the selected simplex");
        std::sort(now.data(), now.data() + now.size());
        Ids selected(ids);
        std::sort(selected.data(), selected.data() + selected.size());
        if (!(now.array() == selected.array()).all())
            throw std::invalid_argument("Site is not in the selected simplex");
        new_id(next_id_);
        auto v = q.kind == Tr::IN_FACE ? tr_.insert_in_face(p, q.face) :
                 q.kind == Tr::IN_FACET ? tr_.insert_in_facet(p, q.facet) :
                                          tr_.insert_in_full_cell(p, q.cell);
        return record_unweighted(k, v);
    }

    int insert_outside(const Row& row)
    {
        const Key k = key(row, ambient_);
        const auto p = point(k);
        const auto q = locate(p);
        if (q.kind != Tr::OUTSIDE_AFFINE_HULL && q.kind != Tr::OUTSIDE_CONVEX_HULL)
            throw std::invalid_argument("Site must be outside the affine or convex hull");
        new_id(next_id_);
        return record_unweighted(k, q.kind == Tr::OUTSIDE_AFFINE_HULL ?
                                 tr_.insert_outside_affine_hull(p) : tr_.insert_outside_convex_hull(p, q.cell));
    }

    int insert_in_cavity(const Row& row, const Ids& cell_rows)
    {
        if (tr_.current_dimension() != ambient_ || !cell_rows.size())
            throw std::invalid_argument("Expected a nonempty cavity in a full-dimensional triangulation");
        const Key k = key(row, ambient_);
        const auto p = point(k);
        const auto q = locate(p);
        if (q.kind == Tr::ON_VERTEX || q.kind == Tr::OUTSIDE_CONVEX_HULL || q.kind == Tr::OUTSIDE_AFFINE_HULL)
            throw std::invalid_argument("Cavity insertion requires a distinct site inside the convex hull");
        const auto all = cell_handles(false);
        std::vector<Cell> cells;
        std::set<Cell> selected;
        for (Eigen::Index i = 0; i < cell_rows.size(); ++i) {
            const int i_cell = cell_rows(i);
            if (i_cell < 0 || static_cast<std::size_t>(i_cell) >= all.size() ||
                !selected.insert(all[i_cell]).second)
                throw std::invalid_argument("Invalid or repeated finite cavity cell row");
            cells.push_back(all[i_cell]);
        }
        if (!selected.contains(q.cell)) throw std::invalid_argument("Site is not in a selected cavity cell");
        std::set<Cell> connected{cells.front()};
        std::vector<Cell> stack{cells.front()};
        for (std::size_t i = 0; i < stack.size(); ++i)
            for (int j = 0; j <= ambient_; ++j) {
                const Cell n = stack[i]->neighbor(j);
                if (selected.contains(n) && connected.insert(n).second) stack.push_back(n);
            }
        if (connected.size() != selected.size()) throw std::invalid_argument("Cavity cells must be connected");

        const auto orientation = tr_.geom_traits().orientation_d_object();
        std::vector<Facet> facets;
        std::map<std::vector<int>, std::vector<std::size_t>> ridge_to_faces;
        std::set<int> old_vertices, boundary_vertices;
        std::vector<Point> original;
        original.reserve(ambient_ + 1);
        for (const Cell& c : cells) {
            original.clear();
            for (int j = 0; j <= ambient_; ++j) {
                old_vertices.insert(id(c->vertex(j)));
                original.push_back(c->vertex(j)->point());
            }
            const auto direction = orientation(original.begin(), original.end());
            for (int j = 0; j <= ambient_; ++j) {
                if (selected.contains(c->neighbor(j))) continue;
                auto changed = original;
                changed[j] = p;
                if (direction == CGAL::ZERO || orientation(changed.begin(), changed.end()) != direction)
                    throw std::invalid_argument("Site must see each cavity boundary facet strictly from the inside");
                std::vector<int> boundary;
                for (int k = 0; k <= ambient_; ++k)
                    if (k != j) {
                        const int index = id(c->vertex(k));
                        boundary_vertices.insert(index);
                        boundary.push_back(index);
                    }
                std::sort(boundary.begin(), boundary.end());
                for (std::size_t k = 0; k < boundary.size(); ++k) {
                    auto ridge = boundary;
                    ridge.erase(ridge.begin() + k);
                    ridge_to_faces[ridge].push_back(facets.size());
                }
                facets.emplace_back(c, j);
            }
        }
        if (facets.empty() || boundary_vertices != old_vertices)
            throw std::invalid_argument("Cavity insertion would lose existing vertices");
        std::vector<std::vector<std::size_t>> adjacent(facets.size());
        for (const auto& [ridge, incidence] : ridge_to_faces) {
            if (incidence.size() != 2) throw std::invalid_argument("Cavity boundary is nonmanifold");
            adjacent[incidence[0]].push_back(incidence[1]);
            adjacent[incidence[1]].push_back(incidence[0]);
        }
        std::set<std::size_t> visited{0};
        std::vector<std::size_t> walk{0};
        for (std::size_t i = 0; i < walk.size(); ++i)
            for (const auto j : adjacent[walk[i]])
                if (visited.insert(j).second) walk.push_back(j);
        if (walk.size() != facets.size()) throw std::invalid_argument("Cavity boundary must be connected");
        new_id(next_id_);
        return record_unweighted(k, tr_.insert_in_hole(p, cells.begin(), cells.end(), facets.front()));
    }
};
}

void bind_delaunay_nd_state(nb::module_& m);
void bind_regular_nd_state(nb::module_& m);

NB_MODULE(_triangulation_nd_state, m)
{
    auto py = nb::class_<Plain>(m, "TriangulationND");
    py.def(nb::init<const Rows&>(), "points"_a)
        .def("insert", &Plain::insert, "point"_a)
        .def("get_containing_cell", &Plain::get_containing_cell, "point"_a)
        .def("get_location", &Plain::get_location, "point"_a)
        .def("insert_in_simplex", &Plain::insert_in_simplex, "point"_a, "vertices"_a)
        .def("insert_outside", &Plain::insert_outside, "point"_a)
        .def("insert_in_cavity", &Plain::insert_in_cavity, "point"_a, "cells"_a);
    register_common<Plain>(py);
    bind_delaunay_nd_state(m);
    bind_regular_nd_state(m);
}
