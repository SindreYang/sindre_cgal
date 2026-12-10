// CGAL Jet 与 VCM 法线估计，沿用现有点坐标/法线成对返回契约。
#include "compas.h"
#include <CGAL/jet_estimate_normals.h>
#include <CGAL/mst_orient_normals.h>
#include <CGAL/property_map.h>
#include <CGAL/vcm_estimate_normals.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>

namespace {
using compas::Point;
using compas::Vector;
using Matrix = compas::RowMatrixXd;
using Entry = std::pair<Point, Vector>;

// VCM 球的平面裁剪与矩计算需要在 double 的安全尺度内。
bool valid_radius(double r)
{
    return std::isfinite(r) && r >= 1e-30 && r <= 1e30;
}

std::tuple<Matrix, Matrix> estimate(Eigen::Ref<const Matrix> points, int neighbors,
                                   bool erase, bool vcm, double offset, double convolution)
{
    const Eigen::Index n = points.rows();
    if (points.cols() != 3 || n < (vcm ? 4 : 6) || n > (std::numeric_limits<int>::max)() ||
        !points.allFinite() || points.cwiseAbs().maxCoeff() > (vcm ? 1e30 : 1e100)) {
        throw std::invalid_argument("Expected a finite Nx3 surface point cloud in a numerically safe range");
    }
    if (neighbors < (vcm ? 2 : 5)) {
        throw std::invalid_argument("Jet requires at least five neighbors; VCM orientation requires at least two");
    }
    if (vcm && (!valid_radius(offset) || (convolution != 0 && !valid_radius(convolution)))) {
        throw std::invalid_argument("Invalid VCM offset or convolution radius");
    }

    std::vector<Entry> oriented;
    oriented.reserve(n);
    {
        std::set<Point> seen;
        for (Eigen::Index i = 0; i < n; ++i) {
            const Point p(points(i, 0), points(i, 1), points(i, 2));
            if (!seen.insert(p).second) {
                throw std::invalid_argument("Jet and VCM require distinct input points");
            }
            oriented.emplace_back(p, CGAL::NULL_VECTOR);
        }
    }

    const Point& a = oriented[0].first;
    const Point& b = oriented[1].first;
    const auto c = std::find_if(oriented.cbegin() + 2, oriented.cend(), [&](const Entry& e) {
        return !CGAL::collinear(a, b, e.first);
    });
    if (c == oriented.cend()) {
        throw std::invalid_argument("Jet and VCM require non-collinear points");
    }

    const unsigned k = static_cast<unsigned>(std::min<Eigen::Index>(neighbors, n - 1));
    const auto params = CGAL::parameters::point_map(CGAL::First_of_pair_property_map<Entry>())
        .normal_map(CGAL::Second_of_pair_property_map<Entry>());
    if (vcm) {
        CGAL::vcm_estimate_normals(oriented, offset, convolution, params);
    } else {
        CGAL::jet_estimate_normals<CGAL::Sequential_tag>(oriented, k, params.degree_fitting(2));
    }
    for (auto& e : oriented) {
        const double norm_squared = e.second.squared_length();
        if (!std::isfinite(norm_squared) || norm_squared <= 0) {
            throw std::runtime_error("CGAL normal estimation produced a zero or non-finite normal");
        }
        e.second = e.second / std::sqrt(norm_squared);
    }

    // 与 PCA 路径一致：MST 可重排，点与其法线始终成对输出。
    if (const auto end = CGAL::mst_orient_normals(oriented, k, params); erase) {
        oriented.erase(end, oriented.end());
    }
    Matrix p(oriented.size(), 3), normals(oriented.size(), 3);
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(oriented.size()); ++i) {
        const auto& [x,y] = oriented[i];
        p.row(i) << x.x(), x.y(), x.z();
        normals.row(i) << y.x(), y.y(), y.z();
    }
    return {std::move(p), std::move(normals)};
}
} // namespace

NB_MODULE(_advanced_normals, m)
{
    m.def("estimate", &estimate, "points"_a, "neighbors"_a, "erase"_a, "vcm"_a,
          "offset_radius"_a, "convolution_radius"_a);
}
