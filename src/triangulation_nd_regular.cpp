// 动态维原生正则剖分的功率冲突域、插入及指定星形邻域中的条件插入。
#include "triangulation_nd_common.h"
#include <CGAL/Regular_triangulation.h>
#include <nanobind/stl/optional.h>
#include <optional>

namespace {
using namespace tri_nd;
using Tr = CGAL::Regular_triangulation<K>;

class Regular : public State<Tr>
{
    using Weighted = Tr::Weighted_point;
    std::map<Key, double> power_;

    Weighted point(const Key& coords, double weight) const
    {
        if (!std::isfinite(weight)) throw std::invalid_argument("Expected a finite power weight");
        return Weighted(Point(coords.begin(), coords.end()), weight);
    }

    std::optional<int> repeat(const Key& row, double weight) const
    {
        const auto it = sites_.find(row);
        if (it == sites_.end()) return std::nullopt;
        if (power_.at(row) != weight)
            throw std::invalid_argument("Same coordinate with a different power weight");
        return it->second;
    }

    int store(const Key& row, double weight)
    {
        const int index = new_id(next_id_);
        sites_.emplace(row, index);
        power_.emplace(row, weight);
        ++next_id_;
        refresh_visible([](const Vertex& v) { return v->point().point(); });
        return index;
    }

public:
    Regular(const Rows& rows, const Eigen::VectorXd& weights) : State(rows)
    {
        if (weights.size() != rows.rows() || !weights.allFinite())
            throw std::invalid_argument("Expected one finite power weight per input site");
        for (Eigen::Index i = 0; i < rows.rows(); ++i) {
            const auto row = key(rows.row(i), ambient_);
            if (repeat(row, weights(i))) throw std::invalid_argument("Duplicate weighted input sites");
            sites_.emplace(row, new_id(next_id_));
            power_.emplace(row, weights(i));
            tr_.insert(point(row, weights(i)));
            ++next_id_;
        }
        refresh_visible([](const Vertex& v) { return v->point().point(); });
    }

    int insert(const Row& value, double weight)
    {
        const auto row = key(value, ambient_);
        if (const auto id = repeat(row, weight)) return *id;
        new_id(next_id_);
        tr_.insert(point(row, weight));
        return store(row, weight);
    }

    std::optional<int> insert_if_in_star(const Row& value, double weight, int anchor)
    {
        const auto row = key(value, ambient_);
        const auto center = by_id(anchor);
        if (repeat(row, weight)) throw std::invalid_argument("Star insertion requires a new site");
        const Weighted p = point(row, weight);
        if (tr_.current_dimension() < 1) throw std::invalid_argument("Star insertion requires dimension >= 1");
        const auto q = locate(p);
        if (q.kind == Tr::OUTSIDE_AFFINE_HULL)
            throw std::invalid_argument("Star insertion cannot enlarge the affine hull");
        new_id(next_id_);
        const auto v = tr_.insert_if_in_star(p, center, q.kind, q.face, q.facet, q.cell);
        if (v == Vertex{}) return std::nullopt;
        return store(row, weight);
    }

    Conflicts get_conflicts(const Row& value, double weight) const
    {
        const auto row = key(value, ambient_);
        if (repeat(row, weight)) throw std::invalid_argument("Conflict query must be a new weighted site");
        return conflict_zone<true>(point(row, weight));
    }

    Location get_location(const Row& value, double weight) const
    {
        return get_location_for(point(key(value, ambient_), weight));
    }

    Ids get_hidden_vertices() const
    {
        Ids hidden(sites_.size() - vertices_.size());
        Eigen::Index i = 0;
        for (const auto& [row, id] : sites_)
            if (!vertices_.contains(id)) hidden(i++) = id;
        if (i > 1) std::sort(hidden.data(), hidden.data() + i);
        return hidden;
    }
};
}

void bind_regular_nd_state(nb::module_& m)
{
    auto py = nb::class_<Regular>(m, "RegularTriangulationND");
    py.def(nb::init<const Rows&, const Eigen::VectorXd&>(), "points"_a, "weights"_a)
        .def("insert", &Regular::insert, "point"_a, "weight"_a)
        .def("insert_if_in_star", &Regular::insert_if_in_star, "point"_a, "weight"_a, "anchor"_a)
        .def("get_location", &Regular::get_location, "point"_a, "weight"_a)
        .def("get_conflicts", &Regular::get_conflicts, "point"_a, "weight"_a)
        .def("get_hidden_vertices", &Regular::get_hidden_vertices);
    register_common<Regular>(py);
}
