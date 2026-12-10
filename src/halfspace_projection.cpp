// 通过 CGAL 精确二次规划求欧氏投影；不构造交集的顶点或包围盒。
#include "compas.h"
#include <CGAL/Exact_rational.h>
#include <CGAL/QP_functions.h>
#include <CGAL/QP_models.h>
#include <cmath>
#include <limits>
#include <vector>

namespace {
using Q = CGAL::Exact_rational;
using Program = CGAL::Quadratic_program<Q>;
using Matrix = compas::RowMatrixXd;
using Vector = Eigen::VectorXd;
using Indices = Eigen::VectorXi;
using Result = std::tuple<Matrix, Vector, Indices, Indices>;

Q quotient(const CGAL::Quotient<Q>& value)
{
    return value.numerator() / value.denominator();
}

Result project(const Matrix& points, const Matrix& normals, const Vector& offsets)
{
    const auto limit = (std::numeric_limits<int>::max)();
    if ((points.cols() != 2 && points.cols() != 3) || normals.cols() != points.cols() ||
        offsets.size() != normals.rows() || points.rows() >= limit || normals.rows() >= limit ||
        !points.allFinite() || !normals.allFinite() || !offsets.allFinite())
        throw std::invalid_argument("Expected finite (N,D) points, (M,D) normals and (M,) offsets, D=2 or 3");
    const auto dim = static_cast<int>(points.cols());

    // 变量无默认下界；目标省略常数项，不改变最优点。
    Program problem(CGAL::SMALLER, false, Q(0), false, Q(0));
    for (int j = 0; j < dim; ++j) problem.set_d(j, j, Q(2));
    for (int i = 0; i < normals.rows(); ++i) {
        if ((normals.row(i).array() == 0).all())
            throw std::invalid_argument("Halfspace normal at row " + std::to_string(i) + " is zero");
        for (int j = 0; j < dim; ++j) problem.set_a(j, i, Q(normals(i, j)));
        problem.set_b(i, Q(offsets(i)));
    }

    Matrix projected(points.rows(), dim);
    Vector distances(points.rows());
    Indices starts(points.rows() + 1);
    starts(0) = 0;
    std::vector<int> active;
    CGAL::Quadratic_program_options options;
    options.set_pricing_strategy(CGAL::QP_BLAND);

    // 空查询仍求解一次以确认区域非空。
    for (Eigen::Index i = 0; i < (std::max)(points.rows(), Eigen::Index(1)); ++i) {
        for (int j = 0; j < dim; ++j)
            problem.set_c(j, points.rows() == 0 ? Q(0) : -Q(2) * Q(points(i, j)));
        auto solution = CGAL::solve_quadratic_program(problem, Q(), options);
        if (!solution.solves_quadratic_program(problem))
            throw std::runtime_error("CGAL returned an invalid exact projection certificate");
        if (solution.is_infeasible()) throw std::invalid_argument("Halfspace intersection is empty");
        if (!solution.is_optimal()) throw std::runtime_error("CGAL did not obtain a unique Euclidean projection");
        if (points.rows() == 0) break;

        const auto variables = solution.variable_values_begin();
        Q delta[3], scale(0);
        bool rounded_to_query = true;
        for (int j = 0; j < dim; ++j) {
            const Q x = quotient(variables[j]);
            delta[j] = x - Q(points(i, j));
            scale = (std::max)(scale, Q(CGAL::abs(delta[j])));
            const double rounded = CGAL::to_double(x);
            if (!std::isfinite(rounded) || (rounded == 0 && x != 0))
                throw std::overflow_error("Projected coordinate is outside float64 range");
            projected(i, j) = rounded;
            rounded_to_query &= rounded == points(i, j);
        }
        double norm = 0;
        if (scale != 0) {
            if (rounded_to_query) throw std::overflow_error("Projection and query coincide at float64 precision");
            // 先精确缩放，防止求平方时溢出或下溢。
            for (int j = 0; j < dim; ++j) norm = std::hypot(norm, CGAL::to_double(Q(delta[j] / scale)));
            norm = CGAL::to_double(Q(scale * Q(norm)));
            if (!std::isfinite(norm) || norm == 0)
                throw std::overflow_error("Distance is outside float64 range");
        }
        distances(i) = norm;

        // 输出非零 KKT 乘子选择的原始行；避免冗余活动面导致密集数组。
        auto multiplier = solution.optimality_certificate_begin();
        for (int j = 0; j < normals.rows(); ++j, ++multiplier) {
            if (quotient(*multiplier) > 0) {
                if (active.size() >= static_cast<std::size_t>(limit - 1))
                    throw std::overflow_error("Too many active constraints for int32 offsets");
                active.push_back(j);
            }
        }
        starts(i + 1) = static_cast<int>(active.size());
    }
    Indices rows(active.size());
    for (Eigen::Index i = 0; i < rows.size(); ++i) rows(i) = active[i];
    return {std::move(projected), std::move(distances), std::move(starts), std::move(rows)};
}
}

NB_MODULE(_halfspace_projection, m)
{
    m.def("project", &project, "points"_a, "normals"_a, "offsets"_a, nb::call_guard<nb::gil_scoped_release>());
}
