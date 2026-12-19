// 基础三维剖分的原生定位、线段行走、定点插入与翻转。
#include "tri3_common.h"
#include <memory>

namespace {
using namespace tri3;
using Vertex = CGAL::Triangulation_vertex_base_with_info_3<int, K>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, CGAL::Triangulation_cell_base_3<K>>;
using Tr = CGAL::Triangulation_3<K, Tds>;
using Token = std::shared_ptr<const int>;

struct Located {
    Point point;
    Tr::Locate_type state;
    Tr::Cell_handle cell;
    int i = -1, j = -1;
    Token token;
    Location result;
};

class BaseTriangulation : public IndexedUnweighted<Tr>
{
    Token revision_ = std::make_shared<const int>(0);

    void invalidate() { revision_ = std::make_shared<const int>(0); }

    std::pair<Point, Point> checked_segment(const Row& a, const Row& b) const
    {
        const auto p = point(a), q = point(b);
        if (tr_.dimension() != 3 || p == q)
            throw std::invalid_argument("Segment traversal needs a 3D triangulation and two different endpoints");
        return {p, q};
    }

public:
    explicit BaseTriangulation(const Rows& rows) : IndexedUnweighted(rows) {}

    Located get_location(const Row& row) const
    {
        Located s{point(row), Tr::OUTSIDE_AFFINE_HULL, {}, -1, -1, revision_, {}};
        s.cell = tr_.locate(s.point, s.state, s.i, s.j);
        s.result = location(tr_, s.state, s.cell, s.i, s.j);
        return s;
    }

    int insert(const Row& row)
    {
        const auto p = point(row);
        if (!ids_.contains(p)) invalidate();
        return insert_native(p);
    }

    int insert_located(const Located& s)
    {
        if (s.token != revision_) throw std::invalid_argument("Location belongs to another or earlier triangulation state");
        const auto it = ids_.find(s.point);
        if (it != ids_.end()) return it->second;
        checked_id(next_id_);
        invalidate();
        return add(s.point, tr_.insert(s.point, s.state, s.cell, s.i, s.j));
    }

    int insert_outside(const Row& row)
    {
        const auto s = get_location(row);
        if (s.state != Tr::OUTSIDE_CONVEX_HULL && s.state != Tr::OUTSIDE_AFFINE_HULL)
            throw std::invalid_argument("Point must be outside the convex or affine hull");
        checked_id(next_id_);
        invalidate();
        auto v = s.state == Tr::OUTSIDE_CONVEX_HULL
            ? tr_.insert_outside_convex_hull(s.point, s.cell) : tr_.insert_outside_affine_hull(s.point);
        return add(s.point, v);
    }

    bool flip_edge(int a, int b)
    {
        if (tr_.dimension() != 3 || a == b) throw std::invalid_argument("Expected two distinct finite vertex IDs in 3D");
        const auto u = vertex_for<Tr>(vertices_, a), v = vertex_for<Tr>(vertices_, b);
        Tr::Cell_handle c;
        int i = -1, j = -1;
        if (!tr_.is_edge(u, v, c, i, j)) throw std::invalid_argument("IDs are not an edge");
        if (tr_.number_of_vertices() < 5) return false;
        invalidate();
        return tr_.flip(c, i, j);
    }

    bool flip_facet(const Eigen::RowVector3i& ids)
    {
        if (tr_.dimension() != 3) throw std::invalid_argument("Facet flip requires a 3D triangulation");
        const auto f = facet_for(tr_, vertices_, ids);
        if (tr_.number_of_vertices() < 5) return false;
        invalidate();
        return tr_.flip(f.first, f.second);
    }

    Matrix get_segment_cells(const Row& a, const Row& b) const
    {
        const auto [p, q] = checked_segment(a, b);
        std::vector<std::array<int, 4>> cells;
        for (const auto& c : tr_.segment_traverser_cell_handles(p, q)) cells.push_back(cell_ids(tr_, c));
        return matrix(cells);
    }

    Matrix get_segment_simplices(const Row& a, const Row& b) const
    {
        const auto [p, q] = checked_segment(a, b);
        std::vector<std::array<int, 5>> rows;
        for (const auto& s : tr_.segment_traverser_simplices(p, q)) {
            std::array<int, 5> row{s.dimension(), -1, -1, -1, -1};
            switch (s.dimension()) {
            case 0:
                row[1] = id(tr_, static_cast<Tr::Vertex_handle>(s));
                break;
            case 1: {
                const Tr::Edge e = s;
                row[1] = id(tr_, e.first->vertex(e.second));
                row[2] = id(tr_, e.first->vertex(e.third));
                break;
            }
            case 2: {
                const auto f = facet_ids(tr_, static_cast<Tr::Facet>(s));
                std::copy(f.begin(), f.end(), row.begin() + 1);
                break;
            }
            case 3: {
                const auto c = cell_ids(tr_, static_cast<Tr::Cell_handle>(s));
                std::copy(c.begin(), c.end(), row.begin() + 1);
                break;
            }
            default: throw std::runtime_error("Unexpected native segment simplex");
            }
            rows.push_back(row);
        }
        return matrix(rows);
    }
};
} // namespace

void bind_fast_triangulation_3(nb::module_& m);
NB_MODULE(_tri3_base, m)
{
    nb::class_<Located>(m, "Triangulation3Location")
        .def_prop_ro("kind", [](const Located& v) { return std::get<0>(v.result); })
        .def_prop_ro("vertex_ids", [](const Located& v) { return std::get<1>(v.result); });
    nb::class_<BaseTriangulation>(m, "BaseTriangulation3")
        .def(nb::init<const Rows&>(), "points"_a)
        .def("get_dimension", [](const BaseTriangulation& s) { return s.get_dimension(); })
        .def("get_finite_cells", [](const BaseTriangulation& s) { return s.get_finite_cells(); })
        .def("get_location", &BaseTriangulation::get_location, "point"_a)
        .def("insert", &BaseTriangulation::insert, "point"_a)
        .def("insert_located", &BaseTriangulation::insert_located, "location"_a)
        .def("insert_outside", &BaseTriangulation::insert_outside, "point"_a)
        .def("flip_edge", &BaseTriangulation::flip_edge, "first"_a, "second"_a)
        .def("flip_facet", &BaseTriangulation::flip_facet, "ids"_a)
        .def("get_segment_cells", &BaseTriangulation::get_segment_cells, "start"_a, "stop"_a)
        .def("get_segment_simplices", &BaseTriangulation::get_segment_simplices, "start"_a, "stop"_a);
    bind_fast_triangulation_3(m);
}
