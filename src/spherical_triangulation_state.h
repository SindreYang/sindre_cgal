// 球面原生剖分状态、稳定节点号、定位、冲突区域及球面/三维对偶。
#pragma once
#include "tri3_common.h"

#include <CGAL/Delaunay_triangulation_on_sphere_2.h>
#include <CGAL/Delaunay_triangulation_on_sphere_traits_2.h>
#include <CGAL/Projection_on_sphere_traits_3.h>
#include <iterator>
#include <type_traits>

namespace spherical_state {
using K = compas::Kernel;
using P3 = K::Point_3;
using Row = Eigen::RowVector3d;
using Rows = compas::RowMatrixXd;
using Matrix = compas::RowMatrixXi;
using Ids = Eigen::VectorXi;
using Arc = std::tuple<Rows, Row, Row, double>;

template<class Traits>
class State
{
    using Tr = CGAL::Delaunay_triangulation_on_sphere_2<Traits>;
    using P = typename Tr::Point;
    using Vertex = typename Tr::Vertex_handle;
    using Face = typename Tr::Face_handle;
    using Edge = typename Tr::Edge;
    static constexpr bool projected = !std::is_same_v<P, P3>;

    Tr tr_{Traits(P3(0, 0, 0), 1)};
    Row center_;
    double radius_;
    std::map<int, Vertex> vertices_;
    std::map<Vertex, int> ids_;
    int next_id_ = 0;

    P local(const Row& p) const
    {
        if (!p.allFinite()) throw std::invalid_argument("Expected finite XYZ coordinates");
        const Row delta = p - center_;
        if (!delta.allFinite()) throw std::overflow_error("Sphere direction outside float64 range");
        if constexpr (projected) {
            const double scale = delta.cwiseAbs().maxCoeff();
            if (scale == 0) throw std::invalid_argument("The sphere center has no radial direction");
            const Row n = (delta / scale).normalized();
            return P(P3(n(0), n(1), n(2)));
        } else {
            // 仅读取给定的球面点，绝不存入并自动投影一个非球面坐标。
            const Row n = delta / radius_;
            if (!n.allFinite()) throw std::overflow_error("Sphere coordinate outside float64 range");
            return P3(n(0), n(1), n(2));
        }
    }

    template<class Point>
    Row world(const Point& p) const
    {
        const Row local(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()));
        const Row xyz = center_ + radius_ * local;
        const Row round_trip = (xyz - center_) / radius_;
        if (!xyz.allFinite() || !round_trip.allFinite() || (round_trip - local).cwiseAbs().maxCoeff() > 1e-8)
            throw std::overflow_error("Sphere coordinates lose precision in world float64 conversion");
        return xyz;
    }

    template<class RealArc>
    Arc arc_data(const RealArc& arc) const
    {
        Rows endpoints(2, 3);
        endpoints.row(0) = world(arc.source());
        endpoints.row(1) = world(arc.target());
        if ((endpoints.row(0).array() == endpoints.row(1).array()).all())
            throw std::overflow_error("Distinct arc endpoints collapse in world coordinates");
        const auto circle = arc.supporting_circle();
        const auto normal = circle.supporting_plane().orthogonal_vector();
        Row n(CGAL::to_double(normal.x()), CGAL::to_double(normal.y()), CGAL::to_double(normal.z()));
        const double scale = n.cwiseAbs().maxCoeff();
        if (!(scale > 0) || !std::isfinite(scale)) throw std::runtime_error("Invalid native spherical arc normal");
        n = (n / scale).normalized();
        const double r = std::sqrt(CGAL::to_double(circle.squared_radius())) * radius_;
        if (!(r > 0) || !std::isfinite(r)) throw std::overflow_error("Spherical arc radius outside float64 range");
        return {std::move(endpoints), world(circle.center()), std::move(n), r};
    }

    static void check_arc_endpoints(const P3& a, const P3& b)
    {
        if (CGAL::collinear(P3(0, 0, 0), a, b))
            throw std::invalid_argument("Cannot construct unique spherical arc for coincident or antipodal endpoints");
    }

    Vertex vertex(int id) const
    {
        const auto it = vertices_.find(id);
        if (it == vertices_.end()) throw std::invalid_argument("Unknown spherical triangulation vertex ID");
        return it->second;
    }

    std::array<int, 3> face_ids(Face f) const
    {
        return {ids_.at(f->vertex(0)), ids_.at(f->vertex(1)), ids_.at(f->vertex(2))};
    }

    std::array<int, 2> edge_ids(const Edge& e) const
    {
        return {ids_.at(e.first->vertex(tr_.ccw(e.second))), ids_.at(e.first->vertex(tr_.cw(e.second)))};
    }

    Edge edge(int a, int b) const
    {
        if (tr_.dimension() != 2 || a == b)
            throw std::invalid_argument("Expected a finite spherical edge in dimension 2");
        Face f;
        int i = -1;
        if (!tr_.tds().is_edge(vertex(a), vertex(b), f, i))
            throw std::invalid_argument("IDs are not an edge of the spherical triangulation");
        return Edge(f, i);
    }

    Face face(const Eigen::RowVector3i& ids) const
    {
        if (tr_.dimension() != 2 || ids(0) == ids(1) || ids(0) == ids(2) || ids(1) == ids(2))
            throw std::invalid_argument("Expected distinct IDs of a spherical face in dimension 2");
        Face f;
        if (!tr_.tds().is_face(vertex(ids(0)), vertex(ids(1)), vertex(ids(2)), f))
            throw std::invalid_argument("IDs are not a face of the spherical triangulation");
        if (tr_.is_ghost(f)) throw std::invalid_argument("Expected a solid spherical face");
        return f;
    }

    std::pair<Face, typename Tr::Locate_type> locate(const P& q, int& i) const
    {
        typename Tr::Locate_type kind;
        const auto f = tr_.locate(q, kind, i, Face{});
        // 6.2.1 EPICK 将精确顶点命中也归入 TOO_CLOSE；只升级相等的存储点。
        if (kind == Tr::TOO_CLOSE && f != Face{} && i >= 0 && i < 3) {
            const auto v = f->vertex(i);
            if (v != Vertex{} && static_cast<const P3&>(q) == static_cast<const P3&>(tr_.point(v)))
                kind = Tr::VERTEX;
        }
        return {f, kind};
    }

public:
    State(const Rows& points, const Row& center, double radius) : center_(center), radius_(radius)
    {
        tri3::check_rows(points);
        if (!center.allFinite() || !std::isfinite(radius) || !(radius > 0))
            throw std::invalid_argument("Expected a finite sphere center and positive finite radius");
        for (Eigen::Index i = 0; i < points.rows(); ++i)
            if (insert(points.row(i)) != i) throw std::invalid_argument("Duplicate spherical site");
    }

    int get_dimension() const { return tr_.dimension(); }

    int insert(const Row& p)
    {
        const P q = local(p);
        int i = -1;
        const auto [f, kind] = locate(q, i);
        if (kind == Tr::NOT_ON_SPHERE) throw std::invalid_argument("Point is not on the supplied sphere");
        if (kind == Tr::TOO_CLOSE) throw std::invalid_argument("Site is too close to an existing sphere vertex");
        if (kind == Tr::VERTEX && f != Face{} && i >= 0 && i < 3)
            return ids_.at(f->vertex(i));
        if constexpr (!projected) (void)world(static_cast<const P3&>(q));
        else (void)world(tr_.construct_point(q));

        const int idx = tri3::checked_id(next_id_);
        const auto v = tr_.insert(q, kind, f, i);
        if (v == Vertex{} || ids_.contains(v)) throw std::runtime_error("CGAL did not create the expected spherical site");
        vertices_.emplace(idx, v);
        ids_.emplace(v, idx);
        ++next_id_;
        return idx;
    }

    void remove(int id)
    {
        const auto v = vertex(id);
        ids_.erase(v);
        vertices_.erase(id);
        tr_.remove(v);
    }

    bool is_valid() const { return tr_.is_valid(); }

    std::tuple<Ids, Rows> get_vertices() const
    {
        Ids ids(vertices_.size());
        Rows points(vertices_.size(), 3);
        Eigen::Index i = 0;
        for (const auto& [id, v] : vertices_) {
            ids(i) = id;
            points.row(i++) = world(tr_.construct_point(tr_.point(v)));
        }
        return {std::move(ids), std::move(points)};
    }

    std::tuple<Matrix, Matrix, Ids, Matrix, Ids> get_topology() const
    {
        std::vector<std::array<int, 3>> faces, neighbors;
        std::vector<std::array<int, 2>> edges;
        std::map<Face, int> face_rows;
        const auto d = tr_.dimension();
        Ids face_types(d == 2 ? tr_.number_of_faces() : 0), edge_types(d >= 1 ? tr_.tds().number_of_edges() : 0);
        if (d == 2) {
            for (const auto& f : tr_.all_face_handles()) {
                const int idx = static_cast<int>(faces.size());
                face_rows.emplace(f, idx);
                face_types(idx) = tr_.is_ghost(f);
                faces.push_back(face_ids(f));
            }
            for (const auto& f : tr_.all_face_handles()) {
                neighbors.push_back({face_rows.at(f->neighbor(0)), face_rows.at(f->neighbor(1)), face_rows.at(f->neighbor(2))});
            }
        }
        if (d >= 1) {
            for (const auto& e : tr_.all_edges()) {
                edge_types(edges.size()) = d != 2 ? 0 : tr_.is_ghost(e) ? 2 : tr_.is_contour(e) ? 1 : 0;
                edges.push_back(edge_ids(e));
            }
            if (static_cast<std::size_t>(edge_types.size()) != edges.size())
                throw std::runtime_error("Inconsistent spherical edge count");
        }
        return {tri3::matrix(faces), tri3::matrix(neighbors), std::move(face_types),
                tri3::matrix(edges), std::move(edge_types)};
    }

    std::tuple<std::string, int, Ids> get_location(const Row& p) const
    {
        int i = -1;
        const auto [f, kind] = locate(local(p), i);
        const std::array<std::string, 8> names{"vertex", "edge", "face", "outside_convex_hull",
            "outside_affine_hull", "contour", "not_on_sphere", "too_close"};
        Ids ids(0);
        if (f != Face{} && tr_.dimension() == 2) {
            const auto corners = face_ids(f);
            ids.resize(3);
            ids << corners[0], corners[1], corners[2];
        } else if (f != Face{} && i >= 0 && i < 3 && (kind == Tr::VERTEX || kind == Tr::TOO_CLOSE)) {
            const auto v = f->vertex(i);
            if (v != Vertex{}) {
                ids.resize(1);
                ids(0) = ids_.at(v);
            }
        }
        return {names.at(kind), i, std::move(ids)};
    }

    std::tuple<Matrix, Matrix> get_conflicts(const Row& p) const
    {
        if (tr_.dimension() != 2) throw std::invalid_argument("Conflict query requires a two-dimensional spherical triangulation");
        const P q = local(p);
        int i = -1;
        const auto [f, kind] = locate(q, i);
        if (kind == Tr::NOT_ON_SPHERE || kind == Tr::TOO_CLOSE || kind == Tr::VERTEX || f == Face{} ||
            !tr_.test_conflict(q, f)) throw std::invalid_argument("Expected a new valid spherical site with an initial conflict");

        std::vector<Face> conflicts;
        std::vector<Edge> boundary;
        // 原生冲突查询保留临时标记，必须清理才能无副作用地重复调用或再插入。
        struct Clear {
            const std::vector<Face>& fs;
            ~Clear() { for (const auto& f : fs) f->tds_data().clear(); }
        } cleanup{conflicts};
        tr_.get_conflicts_and_boundary(q, std::back_inserter(conflicts), std::back_inserter(boundary), f);
        std::vector<std::array<int, 3>> cf;
        std::vector<std::array<int, 2>> be;
        for (const auto& t : conflicts) cf.push_back(face_ids(t));
        for (const auto& e : boundary) be.push_back(edge_ids(e));
        return {tri3::matrix(cf), tri3::matrix(be)};
    }

    Rows get_dual_chord(int first, int second) const
    {
        const auto segment = tr_.dual(edge(first, second));
        Rows result(2, 3);
        result.row(0) = world(segment.source());
        result.row(1) = world(segment.target());
        return result;
    }

    Arc get_dual_arc(int first, int second) const
    {
        const auto e = edge(first, second);
        const auto p = tr_.dual_on_sphere(e.first), q = tr_.dual_on_sphere(e.first->neighbor(e.second));
        check_arc_endpoints(tr_.construct_point(p), tr_.construct_point(q));
        return arc_data(tr_.dual_on_sphere(e));
    }

    Arc get_primal_arc(int first, int second) const
    {
        const auto e = edge(first, second);
        if (tr_.is_ghost(e)) throw std::invalid_argument("A ghost edge has no primal spherical arc");
        check_arc_endpoints(tr_.construct_point(tr_.point(vertex(first))), tr_.construct_point(tr_.point(vertex(second))));
        return arc_data(tr_.segment_on_sphere(e));
    }

    Row get_voronoi_vertex(const Eigen::RowVector3i& ids, bool on_sphere) const
    {
        const auto f = face(ids);
        if (on_sphere) return world(tr_.construct_point(tr_.dual_on_sphere(f)));
        return world(tr_.dual(f));
    }
};

template<class Native>
void register_state(nb::module_& m, const char* name)
{
    nb::class_<Native>(m, name)
        .def(nb::init<const Rows&, const Row&, double>(), "points"_a, "center"_a, "radius"_a)
        .def("get_dimension", &Native::get_dimension)
        .def("get_vertices", &Native::get_vertices)
        .def("get_topology", &Native::get_topology)
        .def("get_location", &Native::get_location, "point"_a)
        .def("insert", &Native::insert, "point"_a)
        .def("remove", &Native::remove, "vertex_id"_a)
        .def("is_valid", &Native::is_valid)
        .def("get_dual_chord", &Native::get_dual_chord, "first"_a, "second"_a)
        .def("get_dual_arc", &Native::get_dual_arc, "first"_a, "second"_a)
        .def("get_primal_arc", &Native::get_primal_arc, "first"_a, "second"_a)
        .def("get_conflicts", &Native::get_conflicts, "point"_a)
        .def("get_voronoi_vertex", &Native::get_voronoi_vertex, "face"_a, "on_sphere"_a);
}
} // namespace spherical_state
