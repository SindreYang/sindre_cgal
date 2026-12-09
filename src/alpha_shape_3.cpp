// CGAL 三维 Alpha Shape：以原点的索引返回体单元与面、边、点边界。
#include "compas.h"

#include <CGAL/Alpha_shape_3.h>
#include <CGAL/Alpha_shape_cell_base_3.h>
#include <CGAL/Alpha_shape_vertex_base_3.h>
#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace {
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Info = CGAL::Triangulation_vertex_base_with_info_3<int, Kernel>;
using Vertex = CGAL::Alpha_shape_vertex_base_3<Kernel, Info>;
using Cell = CGAL::Alpha_shape_cell_base_3<Kernel>;
using Tds = CGAL::Triangulation_data_structure_3<Vertex, Cell>;
using Triangulation = CGAL::Delaunay_triangulation_3<Kernel, Tds>;
using Shape = CGAL::Alpha_shape_3<Triangulation>;
using Points = Eigen::Ref<const compas::RowMatrixXd>;
using Matrix = compas::RowMatrixXi;

template<std::size_t N>
Matrix to_matrix(const std::vector<std::array<int, N>>& rows)
{
    Matrix out(rows.size(), N);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            out(i, j) = rows[i][j];
        }
    }
    return out;
}

// 复用 Delaunay 以及计算好的 Alpha 事件，查询不修改已建立的剖分。
class AlphaShape3
{
    std::unique_ptr<Shape> shape_;

public:
    explicit AlphaShape3(Points points)
    {
        if (points.cols() != 3 || points.rows() < 4 || !points.allFinite() ||
            points.rows() >= (std::numeric_limits<int>::max)()) {
            throw std::invalid_argument("Expected at least four finite Nx3 points with 32-bit row indices");
        }
        std::vector<std::pair<Kernel::Point_3, int>> indexed;
        indexed.reserve(points.rows());
        for (Eigen::Index i = 0; i < points.rows(); ++i) {
            indexed.emplace_back(Kernel::Point_3(points(i, 0), points(i, 1), points(i, 2)), static_cast<int>(i));
        }
        Triangulation dt;
        dt.insert(indexed.begin(), indexed.end());
        if (dt.number_of_vertices() != static_cast<std::size_t>(points.rows())) {
            throw std::invalid_argument("Duplicate points are not supported");
        }
        if (dt.dimension() != 3) {
            throw std::invalid_argument("Points must span 3D and must not be coplanar");
        }
        shape_ = std::make_unique<Shape>(dt, Shape::NT(0), Shape::GENERAL);
    }

    // 体元为正定向，正常边界朝向其邻接体元的外侧。
    std::tuple<Matrix, Matrix, Matrix, Matrix, Eigen::VectorXi> get_shape(double alpha, bool regularized) const
    {
        if (!std::isfinite(alpha) || alpha < 0.0) {
            throw std::invalid_argument("Alpha must be finite and nonnegative (squared radius)");
        }
        const auto& s = *shape_;
        const Shape::NT a(alpha);
        std::vector<std::array<int, 4>> cells;
        std::vector<std::array<int, 3>> boundary, isolated_faces;
        std::vector<std::array<int, 2>> isolated_edges;
        std::vector<int> isolated_vertices;

        for (auto c = s.finite_cells_begin(); c != s.finite_cells_end(); ++c) {
            if (s.classify(c, a) == Shape::INTERIOR) {
                cells.push_back({c->vertex(0)->info(), c->vertex(1)->info(), c->vertex(2)->info(), c->vertex(3)->info()});
            }
        }
        for (auto f = s.finite_facets_begin(); f != s.finite_facets_end(); ++f) {
            const auto type = s.classify(*f, a);
            if (type == Shape::REGULAR) {
                auto inner = *f;
                if (s.classify(inner.first, a) != Shape::INTERIOR) {
                    inner = s.mirror_facet(inner);
                }
                if (s.classify(inner.first, a) != Shape::INTERIOR) {
                    throw std::runtime_error("Alpha boundary facet has no adjacent interior cell");
                }
                auto c = inner.first;
                const int k = inner.second;
                const auto v0 = c->vertex((k + 1) % 4), v1 = c->vertex((k + 2) % 4), v2 = c->vertex((k + 3) % 4);
                std::array<int, 3> ids{v0->info(), v1->info(), v2->info()};
                if (CGAL::orientation(v0->point(), v1->point(), v2->point(), c->vertex(k)->point()) == CGAL::POSITIVE) {
                    std::swap(ids[1], ids[2]);
                }
                boundary.push_back(ids);
            } else if (!regularized && type == Shape::SINGULAR) {
                std::array<int, 3> ids{f->first->vertex((f->second + 1) % 4)->info(),
                                       f->first->vertex((f->second + 2) % 4)->info(),
                                       f->first->vertex((f->second + 3) % 4)->info()};
                std::sort(ids.begin(), ids.end());
                isolated_faces.push_back(ids);
            }
        }
        if (!regularized) {
            for (auto e = s.finite_edges_begin(); e != s.finite_edges_end(); ++e) {
                if (s.classify(*e, a) == Shape::SINGULAR) {
                    int x = e->first->vertex(e->second)->info(), y = e->first->vertex(e->third)->info();
                    isolated_edges.push_back({(std::min)(x, y), (std::max)(x, y)});
                }
            }
            for (auto v = s.finite_vertices_begin(); v != s.finite_vertices_end(); ++v) {
                if (s.classify(v, a) == Shape::SINGULAR) {
                    isolated_vertices.push_back(v->info());
                }
            }
            std::sort(isolated_faces.begin(), isolated_faces.end());
            std::sort(isolated_edges.begin(), isolated_edges.end());
            std::sort(isolated_vertices.begin(), isolated_vertices.end());
        }

        Eigen::VectorXi vertices = Eigen::Map<Eigen::VectorXi>(isolated_vertices.data(), isolated_vertices.size());
        return {to_matrix(cells), to_matrix(boundary), to_matrix(isolated_faces), to_matrix(isolated_edges), std::move(vertices)};
    }

    // 事件值用于选择尺度，转换成 float64 时有可能舍入。
    Eigen::VectorXd get_critical_alphas() const
    {
        Eigen::VectorXd out(std::distance(shape_->alpha_begin(), shape_->alpha_end()));
        Eigen::Index i = 0;
        for (auto it = shape_->alpha_begin(); it != shape_->alpha_end(); ++it) {
            const double value = CGAL::to_double(*it);
            if (!std::isfinite(value)) {
                throw std::overflow_error("A critical alpha exceeds float64 range");
            }
            out[i++] = value;
        }
        return out;
    }
};
} // namespace

NB_MODULE(_alpha_shape_3, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<AlphaShape3>(m, "AlphaShape3")
        .def(nb::init<Points>(), "points"_a)
        .def("get_shape", &AlphaShape3::get_shape, "alpha"_a, "regularized"_a)
        .def("get_critical_alphas", &AlphaShape3::get_critical_alphas);
}
