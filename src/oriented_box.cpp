// 用 CGAL 的三维旋转优化求近似最小包围盒，复核实际浮点输出。
#include "compas.h"
#include <CGAL/optimal_bounding_box.h>
#include <array>
#include <cmath>
#include <numeric>

namespace {
using K = compas::Kernel;
using P = K::Point_3;
using Matrix = compas::RowMatrixXd;

bool spans_volume(const std::vector<P>& p)
{
    std::size_t b = 1;
    while (b < p.size() && p[b] == p[0]) ++b;
    if (b == p.size()) return false;
    std::size_t c = b + 1;
    while (c < p.size() && CGAL::collinear(p[0], p[b], p[c])) ++c;
    if (c == p.size()) return false;
    for (std::size_t d = c + 1; d < p.size(); ++d)
        if (!CGAL::coplanar(p[0], p[b], p[c], p[d])) return true;
    return false;
}

Matrix box(const Matrix& rows)
{
    if (rows.cols() != 3 || rows.rows() < 4 || !rows.allFinite())
        throw std::invalid_argument("Expected at least four finite Nx3 points");

    Eigen::RowVector3d center;
    for (Eigen::Index i = 0; i < 3; ++i)
        center(i) = std::midpoint(rows.col(i).minCoeff(), rows.col(i).maxCoeff());
    auto local = (rows.rowwise() - center).eval();
    const double scale = local.cwiseAbs().maxCoeff();
    if (!(scale > 0 && std::isfinite(scale))) throw std::invalid_argument("Points do not span a finite volume");
    local /= scale;

    std::vector<P> unit;
    std::vector<P> original;
    unit.reserve(rows.rows());
    original.reserve(rows.rows());
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        unit.emplace_back(local(i,0), local(i,1), local(i,2));
        original.emplace_back(rows(i,0), rows(i,1), rows(i,2));
    }
    if (!spans_volume(original) || !spans_volume(unit))
        throw std::invalid_argument("Expected noncoplanar points");

    std::array<P, 8> corners{};
    CGAL::oriented_bounding_box(unit, corners, CGAL::parameters::use_convex_hull(true)
                                                               .random_seed(0x721u));
    Matrix result(8, 3);
    for (Eigen::Index i = 0; i < 8; ++i)
        result.row(i) << corners[i].x(), corners[i].y(), corners[i].z();
    result = ((result * scale).rowwise() + center).eval();
    if (!result.allFinite()) throw std::overflow_error("Box corners exceed float64 range");

    const auto normalized = ((result.rowwise() - center) / scale).eval();
    const auto anchor = normalized.row(0);
    Eigen::Matrix3d basis;
    basis.col(0) = (normalized.row(1) - anchor).transpose();
    basis.col(1) = (normalized.row(3) - anchor).transpose();
    basis.col(2) = (normalized.row(5) - anchor).transpose();
    Eigen::FullPivLU<Eigen::Matrix3d> lu(basis);
    if (lu.rank() < 3) throw std::runtime_error("Box collapsed at float64 precision");

    constexpr double tol = 1e-8;
    const Eigen::Matrix3d gram = basis.transpose() * basis;
    for (int i = 0; i < 3; ++i)
        for (int j = i + 1; j < 3; ++j)
            if (std::abs(gram(i,j)) > tol * std::sqrt(gram(i,i) * gram(j,j)))
                throw std::runtime_error("Box lost orthogonality at float64 precision");

    const Eigen::Matrix3d inverse = lu.inverse();
    const auto check = [&](const Eigen::RowVector3d& row) -> Eigen::Vector3d {
        return (inverse * (row - anchor).transpose()).eval();
    };
    const Eigen::Matrix<double, 8, 3> flags = (Eigen::Matrix<double, 8, 3>() <<
        0,0,0, 1,0,0, 1,1,0, 0,1,0, 0,1,1, 0,0,1, 1,0,1, 1,1,1).finished();
    for (int i = 0; i < 8; ++i) {
        const auto actual = check(normalized.row(i));
        if (!actual.allFinite() || (actual - flags.row(i).transpose()).cwiseAbs().maxCoeff() > tol)
            throw std::runtime_error("Box corner connectivity lost at float64 precision");
    }
    for (Eigen::Index i = 0; i < local.rows(); ++i) {
        const auto actual = check(local.row(i));
        if (!actual.allFinite() || actual.minCoeff() < -tol || actual.maxCoeff() > 1 + tol)
            throw std::runtime_error("Box containment failed at float64 precision");
    }
    return result;
}
}

NB_MODULE(_oriented_box, m)
{
    m.def("get_box", &box, "points"_a, nb::call_guard<nb::gil_scoped_release>());
}
