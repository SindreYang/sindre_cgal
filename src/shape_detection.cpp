// CGAL 区域增长平面检测，返回可直接索引原始点云的标签。
#include "checked_mesh_query.h"
#include <CGAL/Point_set_3.h>
#include <CGAL/Shape_detection/Region_growing/Point_set.h>
#include <CGAL/Shape_detection/Region_growing/Polygon_mesh.h>
#include <CGAL/Shape_detection/Region_growing/Region_growing.h>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>

namespace {
namespace SD = CGAL::Shape_detection;
namespace PS = CGAL::Shape_detection::Point_set;
using Matrix = compas::RowMatrixXd;
using Rows = Eigen::Ref<const Matrix>;
using Cloud = CGAL::Point_set_3<compas::Point>;
using Region = PS::Least_squares_plane_fit_region_for_point_set<Cloud>;

std::tuple<Eigen::VectorXi, Matrix> detect(Rows p, Rows n, int k, double distance, double angle, int min_size,
                                                    bool sort_seeds, double neighbor_radius)
{
    if (p.cols() != 3 || p.rows() < 3 || p.rows() > (std::numeric_limits<int>::max)() ||
        !p.allFinite() || p.cwiseAbs().maxCoeff() > 1e140 ||
        n.rows() != p.rows() || n.cols() != 3 || !n.allFinite()) {
        throw std::invalid_argument("Expected finite Nx3 coordinates and matching normals");
    }
    if (k < 3 || min_size < 3 || !std::isfinite(distance) || distance < 0 ||
        !std::isfinite(distance * distance) || !std::isfinite(angle) || angle < 0 || angle > 90) {
        throw std::invalid_argument("Invalid region-growing neighbors, minimum size, distance or angle");
    }
    if (!std::isfinite(neighbor_radius) || neighbor_radius < 0 ||
        (neighbor_radius != 0 && (!(neighbor_radius * neighbor_radius > 0) ||
                                  !std::isfinite(neighbor_radius * neighbor_radius)))) {
        throw std::invalid_argument("neighbor_radius must have a finite positive squared value");
    }
    Cloud cloud(true);
    std::set<compas::Point> seen;
    for (Eigen::Index i = 0; i < p.rows(); ++i) {
        const compas::Point point(p(i, 0), p(i, 1), p(i, 2));
        const double scale = n.row(i).cwiseAbs().maxCoeff();
        if (!seen.insert(point).second || scale == 0) {
            throw std::invalid_argument("Points must be distinct and normals nonzero");
        }
        const Eigen::RowVector3d unit = (n.row(i) / scale).normalized();
        cloud.insert(point, compas::Vector(unit.x(), unit.y(), unit.z()));
    }
    Eigen::VectorXi labels = Eigen::VectorXi::Constant(p.rows(), -1);
    if (min_size > p.rows()) {
        return {std::move(labels), Matrix(0, 4)};
    }
    auto region = PS::make_least_squares_plane_fit_region(
        cloud, CGAL::parameters::maximum_distance(distance).maximum_angle(angle)
            .minimum_region_size(static_cast<std::size_t>(min_size)));
    using Found = SD::Region_growing<PS::K_neighbor_query_for_point_set<Cloud>, Region>::Primitive_and_region;
    std::vector<Found> found;
    auto grow = [&](auto neighbors) {
        using Detector = SD::Region_growing<decltype(neighbors), Region>;
        if (sort_seeds) {
            auto sorting = PS::make_least_squares_plane_fit_sorting(cloud, neighbors);
            sorting.sort();
            Detector detector(cloud, sorting.ordered(), neighbors, region);
            detector.detect(std::back_inserter(found));
        } else {
            Detector detector(cloud, neighbors, region);
            detector.detect(std::back_inserter(found));
        }
    };
    if (neighbor_radius > 0) {
        grow(PS::make_sphere_neighbor_query(cloud, CGAL::parameters::sphere_radius(neighbor_radius)));
    } else {
        grow(PS::make_k_neighbor_query(
            cloud, CGAL::parameters::k_neighbors(static_cast<std::size_t>(std::min<Eigen::Index>(k, p.rows())))));
    }

    Matrix planes(found.size(), 4);
    for (std::size_t g = 0; g < found.size(); ++g) {
        const auto& [plane, ids] = found[g];
        const double norm = std::hypot(plane.a(), plane.b(), plane.c());
        if (norm == 0 || !std::isfinite(norm) || !std::isfinite(plane.d() / norm)) {
            throw std::runtime_error("CGAL returned a degenerate plane");
        }
        planes.row(g) << plane.a() / norm, plane.b() / norm, plane.c() / norm, plane.d() / norm;
        for (const auto id : ids) {
            const std::size_t i = id;
            if (i >= static_cast<std::size_t>(p.rows()) || labels[i] != -1) {
                throw std::runtime_error("CGAL returned an invalid or duplicate region index");
            }
            labels[i] = static_cast<int>(g);
        }
    }
    return {std::move(labels), std::move(planes)};
}

/// 按共享边的面邻域增长平面区域，不改写输入或输出面编号。
std::tuple<Eigen::VectorXi, Matrix> detect_mesh(
    mesh_query::VRef v, mesh_query::FRef f, double distance, double angle, int min_size)
{
    if (min_size < 1 || !std::isfinite(distance) || distance < 0 ||
        !std::isfinite(distance * distance) || !std::isfinite(angle) || angle < 0 || angle > 90 ||
        (v.size() && v.cwiseAbs().maxCoeff() > 1e50)) {
        throw std::invalid_argument("Invalid planar mesh region settings or coordinate magnitude");
    }
    // 共用转换按 int 预留三倍面数的边容量，先检查乘法范围。
    if (f.rows() > (std::numeric_limits<int>::max)() / 3) {
        throw std::invalid_argument("Too many triangles for mesh index capacity");
    }
    auto mesh = mesh_query::make_query_mesh(v, f);
    // 拒绝精确上非退化、但 double 面法向长度下溢到零的三角面。
    for (Eigen::Index i = 0; i < f.rows(); ++i) {
        const Eigen::Vector3d a = v.row(f(i, 1)) - v.row(f(i, 0));
        const Eigen::Vector3d b = v.row(f(i, 2)) - v.row(f(i, 0));
        const double sq_area = a.cross(b).squaredNorm();
        if (!(sq_area > 0) || !std::isfinite(sq_area)) {
            throw std::invalid_argument("Triangle normal is unusable at float64 precision");
        }
    }

    Eigen::VectorXi labels = Eigen::VectorXi::Constant(f.rows(), -1);
    if (f.rows() < min_size)
        return {std::move(labels), Matrix(0, 4)};

    namespace PM = CGAL::Shape_detection::Polygon_mesh;
    using Mesh = mesh_query::Mesh;
    using Mesh_neighbors = PM::One_ring_neighbor_query<Mesh>;
    using Mesh_region = PM::Least_squares_plane_fit_region<compas::Kernel, Mesh>;
    using Sorting = PM::Least_squares_plane_fit_sorting<compas::Kernel, Mesh, Mesh_neighbors>;
    using Mesh_detector = SD::Region_growing<Mesh_neighbors, Mesh_region>;

    Mesh_neighbors neighbors(mesh);
    Mesh_region region(mesh, CGAL::parameters::maximum_distance(distance).maximum_angle(angle)
                     .minimum_region_size(static_cast<std::size_t>(min_size)));
    Sorting sorting(mesh, neighbors);
    sorting.sort();
    Mesh_detector detector(faces(mesh), sorting.ordered(), neighbors, region);
    std::vector<Mesh_detector::Primitive_and_region> found;
    detector.detect(std::back_inserter(found));

    Matrix planes(found.size(), 4);
    for (std::size_t g = 0; g < found.size(); ++g) {
        const auto& [plane, ids] = found[g];
        const double norm = std::hypot(plane.a(), plane.b(), plane.c());
        if (!(norm > 0) || !std::isfinite(norm) || !std::isfinite(plane.d() / norm)) {
            throw std::runtime_error("CGAL returned a degenerate mesh plane");
        }
        planes.row(g) << plane.a() / norm, plane.b() / norm, plane.c() / norm, plane.d() / norm;
        for (const auto face : ids) {
            const std::size_t i = face.idx();
            if (i >= static_cast<std::size_t>(f.rows()) || labels[i] != -1) {
                throw std::runtime_error("CGAL returned an invalid or duplicate original face index");
            }
            labels[i] = static_cast<int>(g);
        }
    }
    return {std::move(labels), std::move(planes)};
}
} // namespace

NB_MODULE(_shape_detection, m)
{
    m.def("detect_planes", &detect, "points"_a, "normals"_a, "neighbors"_a,
          "max_distance"_a, "max_angle"_a, "min_region_size"_a, "sort_seeds"_a = true, "neighbor_radius"_a = 0.0);
    m.def("detect_mesh_planes", &detect_mesh, "vertices"_a, "faces"_a,
          "max_distance"_a, "max_angle"_a, "min_region_size"_a);
}
