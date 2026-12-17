// CGAL 二维周期 Delaunay 上的原生 Alpha 形状和带整数偏移的轮廓。
#include "periodic_alpha_shape_common.h"
#include <CGAL/Alpha_shape_2.h>
#include <CGAL/Alpha_shape_face_base_2.h>
#include <CGAL/Alpha_shape_vertex_base_2.h>
#include <CGAL/Periodic_2_Delaunay_triangulation_2.h>
#include <CGAL/Periodic_2_Delaunay_triangulation_traits_2.h>

namespace {
using namespace periodic_alpha;
using Point = K::Point_2;
using Gt = CGAL::Periodic_2_Delaunay_triangulation_traits_2<K>;
using Vb = CGAL::Alpha_shape_vertex_base_2<Gt, CGAL::Periodic_2_triangulation_vertex_base_2<Gt>>;
using Fb = CGAL::Alpha_shape_face_base_2<Gt, CGAL::Periodic_2_triangulation_face_base_2<Gt>>;
using Tds = CGAL::Triangulation_data_structure_2<Vb, Fb>;
using Tri = CGAL::Periodic_2_Delaunay_triangulation_2<Gt, Tds>;
using Shape = CGAL::Alpha_shape_2<Tri>;

class PeriodicAlpha2
{
    std::map<Point, int, K::Less_xy_2> ids_;
    K::FT squared_period_;
    std::unique_ptr<Shape> shape_;

public:
    PeriodicAlpha2(const Matrix& rows, const Matrix& origin, double period)
    {
        auto [points, ids] = read<2, Point, K::Less_xy_2>(rows, origin, period);
        squared_period_ = K::FT(period) * K::FT(period);
        Tri dt;
        dt.insert(points.begin(), points.end());
        if (dt.dimension() != 2 || !dt.is_valid() || dt.number_of_vertices() != points.size())
            throw std::invalid_argument("Could not construct a finite two-dimensional periodic triangulation");
        if (dt.number_of_sheets()[0] != 1 && dt.is_triangulation_in_1_sheet()) dt.convert_to_1_sheeted_covering();
        ids_ = std::move(ids);
        shape_ = std::make_unique<Shape>(dt, typename Shape::NT(0), Shape::GENERAL);
    }

    auto get_shape(double alpha, bool regularized)
    {
        auto& s = *shape_;
        const auto a = alpha_to_unit<false>(alpha, squared_period_);
        s.set_mode(regularized ? Shape::REGULARIZED : Shape::GENERAL);
        PeriodicCollection<2, 3> interior;
        PeriodicCollection<2, 2> boundary, singular;
        std::set<int> isolated;
        const auto id = [&](const Point& p) { return ids_.at(p); };
        for (auto f = s.finite_faces_begin(); f != s.finite_faces_end(); ++f)
            if (s.classify(f, a) == Shape::INTERIOR) interior.add(s.periodic_triangle(f), id);
        for (auto e = s.finite_edges_begin(); e != s.finite_edges_end(); ++e) {
            const auto kind = s.classify(*e, a);
            if (kind == Shape::REGULAR) boundary.add(s.periodic_segment(*e), id);
            if (!regularized && kind == Shape::SINGULAR) singular.add(s.periodic_segment(*e), id);
        }
        if (!regularized)
            for (auto v = s.finite_vertices_begin(); v != s.finite_vertices_end(); ++v)
                if (s.classify(v, a) == Shape::SINGULAR) isolated.insert(id(v->point()));
        return std::tuple{interior.to_arrays(), boundary.to_arrays(), singular.to_arrays(), ids_array(isolated)};
    }

    Eigen::VectorXd get_critical_alphas() const { return spectrum(*shape_, squared_period_); }
};
}

NB_MODULE(_periodic_alpha_shape_2, m)
{
    nb::class_<PeriodicAlpha2>(m, "PeriodicAlphaShape2")
        .def(nb::init<const Matrix&, const Matrix&, double>(), "points"_a, "origin"_a, "period"_a)
        .def("get_shape", &PeriodicAlpha2::get_shape, "alpha"_a, "regularized"_a)
        .def("get_critical_alphas", &PeriodicAlpha2::get_critical_alphas);
}
