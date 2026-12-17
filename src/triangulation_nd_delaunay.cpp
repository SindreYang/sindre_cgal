// 动态维原生 Delaunay 的局部删除、稳定索引和只读冲突腔。
#include "triangulation_nd_common.h"
#include <CGAL/Delaunay_triangulation.h>

namespace {
using namespace tri_nd;
using Tr = CGAL::Delaunay_triangulation<K>;

class Delaunay : public State<Tr>
{
    Point point(const Key& coords) const { return Point(coords.begin(), coords.end()); }

public:
    explicit Delaunay(const Rows& rows) : State(rows)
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

    void remove(int index)
    {
        const auto v = by_id(index);
        Key k;
        k.reserve(ambient_);
        for (int i = 0; i < ambient_; ++i) k.push_back(CGAL::to_double(v->point().cartesian(i)));
        tr_.remove(v);
        sites_.erase(k);
        refresh_visible([](const Vertex& v) { return v->point(); });
    }

    Conflicts get_conflicts(const Row& row) const
    {
        const auto k = key(row, ambient_);
        if (sites_.contains(k)) throw std::invalid_argument("Conflict query must be a new Delaunay site");
        return conflict_zone<false>(point(k));
    }

    Location get_location(const Row& row) const { return get_location_for(point(key(row, ambient_))); }
};
}

void bind_delaunay_nd_state(nb::module_& m)
{
    auto py = nb::class_<Delaunay>(m, "DelaunayTriangulationND");
    py.def(nb::init<const Rows&>(), "points"_a)
        .def("insert", &Delaunay::insert, "point"_a)
        .def("remove", &Delaunay::remove, "vertex_id"_a)
        .def("get_location", &Delaunay::get_location, "point"_a)
        .def("get_conflicts", &Delaunay::get_conflicts, "point"_a);
    register_common<Delaunay>(py);
}
