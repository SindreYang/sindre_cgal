// 三维周期 Alpha 形状共用原生周期几何、加权约束和副本去重。
#pragma once
#include "periodic_alpha_shape_common.h"
#include <CGAL/Alpha_shape_3.h>
#include <CGAL/Alpha_shape_cell_base_3.h>
#include <CGAL/Alpha_shape_vertex_base_3.h>

namespace periodic_alpha {
using Point3 = K::Point_3;

inline const Point3& bare(const Point3& p) { return p; }
inline Point3 bare(const K::Weighted_point_3& p) { return p.point(); }

template<class Pair>
Point3 lift(const Pair& p)
{
    const auto xyz = bare(p.first);
    return Point3(xyz.x() + p.second[0], xyz.y() + p.second[1], xyz.z() + p.second[2]);
}

template<class Tri>
class PeriodicAlpha3
{
    using Point = typename Tri::Point;
    using Shape = CGAL::Alpha_shape_3<Tri>;
    static constexpr bool weighted = Tri::Weighted_tag::value;
    std::map<Point3, int, K::Less_xyz_3> ids_;
    std::unique_ptr<Shape> shape_;
    K::FT squared_period_;

public:
    PeriodicAlpha3(const Matrix& rows, const Matrix& origin, double period, const Eigen::VectorXd& weights)
    {
        auto [points, ids] = read<3, Point3, K::Less_xyz_3>(rows, origin, period);
        if ((weighted && weights.size() != rows.rows()) || (!weighted && weights.size()) || !weights.allFinite())
            throw std::invalid_argument("Expected one finite weight per periodic point in weighted mode");
        squared_period_ = K::FT(period) * K::FT(period);
        std::vector<Point> input;
        input.reserve(points.size());
        for (std::size_t i = 0; i < points.size(); ++i) {
            if constexpr (weighted) {
                const K::FT w(weights(i));
                if (w < 0 || w >= squared_period_ / K::FT(64))
                    throw std::invalid_argument("Periodic weight must satisfy 0 <= weight < period**2 / 64");
                input.emplace_back(points[i], w / squared_period_);
            } else input.push_back(points[i]);
        }

        Tri dt;
        dt.insert(input.begin(), input.end());
        if (!dt.is_valid() || dt.number_of_cells() == 0 || dt.number_of_vertices() == 0 ||
            (!weighted && dt.number_of_vertices() != points.size()) || dt.number_of_vertices() > points.size()) {
            throw std::invalid_argument("Could not construct a finite three-dimensional periodic triangulation");
        }
        if (dt.number_of_sheets()[0] != 1 && dt.is_triangulation_in_1_sheet()) dt.convert_to_1_sheeted_covering();
        ids_ = std::move(ids);
        shape_ = std::make_unique<Shape>(dt, typename Shape::NT(0), Shape::GENERAL);
    }

    auto get_shape(double alpha, bool regularized) const
    {
        const auto& s = *shape_;
        const auto a = alpha_to_unit<weighted>(alpha, squared_period_);
        PeriodicCollection<3, 4> interior;
        PeriodicCollection<3, 3> boundary, singular;
        PeriodicCollection<3, 2> edges;
        std::set<int> isolated;
        const auto id = [&](const Point& p) { return ids_.at(bare(p)); };

        for (auto c = s.cells_begin(); c != s.cells_end(); ++c) {
            if (s.classify(c, a) != Shape::INTERIOR) continue;
            auto simplex = s.periodic_tetrahedron(c);
            const auto orientation = CGAL::orientation(lift(simplex[0]), lift(simplex[1]), lift(simplex[2]), lift(simplex[3]));
            if (orientation == CGAL::COPLANAR) throw std::runtime_error("Degenerate native periodic alpha tetrahedron");
            if (orientation == CGAL::NEGATIVE) std::swap(simplex[0], simplex[1]);
            interior.add(simplex, id);
        }
        for (auto f = s.facets_begin(); f != s.facets_end(); ++f) {
            const auto kind = s.classify(*f, a);
            if (kind == Shape::REGULAR) {
                auto face = *f;
                if (s.classify(face.first, a) != Shape::INTERIOR) face = s.mirror_facet(face);
                if (s.classify(face.first, a) != Shape::INTERIOR)
                    throw std::runtime_error("Periodic alpha face with no adjacent solid cell");
                auto simplex = s.periodic_triangle(face);
                const auto inner = s.periodic_tetrahedron(face.first)[face.second];
                const auto orientation = CGAL::orientation(lift(simplex[0]), lift(simplex[1]), lift(simplex[2]), lift(inner));
                if (orientation == CGAL::COPLANAR) throw std::runtime_error("Degenerate native periodic alpha boundary facet");
                if (orientation == CGAL::POSITIVE) std::swap(simplex[1], simplex[2]);
                boundary.add(simplex, id);
            } else if (!regularized && kind == Shape::SINGULAR) {
                singular.add(s.periodic_triangle(*f), id);
            }
        }
        if (!regularized) {
            for (auto e = s.edges_begin(); e != s.edges_end(); ++e)
                if (s.classify(*e, a) == Shape::SINGULAR) edges.add(s.periodic_segment(*e), id);
            for (auto v = s.vertices_begin(); v != s.vertices_end(); ++v)
                if (s.classify(v, a) == Shape::SINGULAR) isolated.insert(id(v->point()));
        }
        return std::tuple{interior.to_arrays(), boundary.to_arrays(), singular.to_arrays(),
                          edges.to_arrays(), ids_array(isolated)};
    }

    Eigen::VectorXi get_hidden_vertices() const
    {
        std::set<int> visible, hidden;
        for (auto v = shape_->vertices_begin(); v != shape_->vertices_end(); ++v)
            visible.insert(ids_.at(bare(v->point())));
        for (const auto& [p, index] : ids_)
            if (!visible.contains(index)) hidden.insert(index);
        return ids_array(hidden);
    }

    Eigen::VectorXd get_critical_alphas() const { return spectrum(*shape_, squared_period_); }
};

template<class Native>
void register_periodic_alpha_3(nb::module_& m, const char* name)
{
    nb::class_<Native>(m, name)
        .def(nb::init<const Matrix&, const Matrix&, double, const Eigen::VectorXd&>(),
             "points"_a, "origin"_a, "period"_a, "weights"_a)
        .def("get_shape", &Native::get_shape, "alpha"_a, "regularized"_a)
        .def("get_critical_alphas", &Native::get_critical_alphas)
        .def("get_hidden_vertices", &Native::get_hidden_vertices);
}
} // namespace periodic_alpha
