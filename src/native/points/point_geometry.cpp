// 凸包、Delaunay 和带权正则四面体剖分。仅返回原始点索引。
#include "compas.h"

#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/convex_hull_3.h>

#include <algorithm>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>

namespace {
using K = compas::Kernel;
using Matrix = Eigen::Ref<const compas::RowMatrixXd>;
using Indices = compas::RowMatrixXi;
using Point2 = K::Point_2;
using Point3 = K::Point_3;

// 限定原点索引可安全装入绑定的 int32 输出。
void validate(Matrix points, Eigen::Index columns)
{
    if (points.cols() != columns || !points.allFinite()
        || points.rows() > (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected finite point coordinates with 32-bit source indices");
    }
}

Indices hull2(Matrix points)
{
    validate(points, 2);
    std::map<Point2, int, K::Less_xy_2> indices;
    std::vector<Point2> input;
    for (Eigen::Index i = 0; i < points.rows(); ++i) {
        const Point2 p(points(i, 0), points(i, 1));
        if (indices.emplace(p, static_cast<int>(i)).second) {
            input.push_back(p);
        }
    }
    std::vector<Point2> boundary;
    if (!input.empty()) {
        CGAL::convex_hull_2(input.begin(), input.end(), std::back_inserter(boundary));
    }
    std::vector<int> perimeter;
    for (const auto& p : boundary) {
        perimeter.push_back(indices.at(p));
    }
    std::rotate(perimeter.begin(), std::min_element(perimeter.begin(), perimeter.end()), perimeter.end());
    Indices result(perimeter.size(), 1);
    for (std::size_t i = 0; i < perimeter.size(); ++i) {
        result(i, 0) = perimeter[i];
    }
    return result;
}

using SourceIndices = std::map<Point3, int, K::Less_xyz_3>;

std::vector<Point3> unique3(Matrix points, SourceIndices& indices)
{
    validate(points, 3);
    std::vector<Point3> result;
    for (Eigen::Index i = 0; i < points.rows(); ++i) {
        const Point3 p(points(i, 0), points(i, 1), points(i, 2));
        if (indices.emplace(p, static_cast<int>(i)).second) {
            result.push_back(p);
        }
    }
    return result;
}

// 去重后用精确谓词判断仿射秩，区分开口平面与闭合体积。
int affine_dimension(const std::vector<Point3>& points)
{
    if (points.size() < 2) {
        return points.empty() ? -1 : 0;
    }
    const auto third = std::find_if(points.begin() + 2, points.end(), [&](const Point3& p) {
        return !CGAL::collinear(points[0], points[1], p);
    });
    if (third == points.end()) {
        return 1;
    }
    const bool has_volume = std::any_of(third + 1, points.end(), [&](const Point3& p) {
        return !CGAL::coplanar(points[0], points[1], *third, p);
    });
    return has_volume ? 3 : 2;
}

void require_volume(const std::vector<Point3>& points)
{
    if (affine_dimension(points) != 3) {
        throw std::invalid_argument("At least four noncoplanar points are required");
    }
}

Indices hull3_faces(Matrix points, bool require_planar)
{
    SourceIndices indices;
    const auto input = unique3(points, indices);
    if (require_planar) {
        if (affine_dimension(input) != 2) {
            throw std::invalid_argument("Expected coplanar points spanning a noncollinear plane");
        }
    } else {
        require_volume(input);
    }

    compas::Mesh hull;
    CGAL::convex_hull_3(input.begin(), input.end(), hull);
    Indices faces(hull.number_of_faces(), 3);
    std::size_t row = 0;
    for (const auto face : hull.faces()) {
        if (hull.degree(face) != 3) {
            throw std::runtime_error("CGAL returned a non-triangular hull face");
        }
        int col = 0;
        for (auto vertex : vertices_around_face(hull.halfedge(face), hull)) {
            faces(row, col++) = indices.at(hull.point(vertex));
        }
        ++row;
    }
    return faces;
}

// 普通和带权剖分共享有限单元导出与方向校验，隐藏点不产生索引。
template<class Triangulation, class GetPoint>
Indices tetrahedra(const Triangulation& t, const SourceIndices& indices, GetPoint point)
{
    if (t.dimension() != 3) {
        throw std::invalid_argument("The visible sites do not span a 3D volume");
    }
    Indices result(t.number_of_finite_cells(), 4);
    Eigen::Index i = 0;
    for (auto cell = t.finite_cells_begin(); cell != t.finite_cells_end(); ++cell, ++i) {
        const auto a = point(cell->vertex(0));
        const auto b = point(cell->vertex(1));
        const auto c = point(cell->vertex(2));
        const auto d = point(cell->vertex(3));
        const auto sign = CGAL::orientation(a, b, c, d);
        if (sign == CGAL::COPLANAR) {
            throw std::runtime_error("CGAL returned a zero-volume tetrahedron");
        }
        result.row(i) << indices.at(a), indices.at(b), indices.at(c), indices.at(d);
        if (sign == CGAL::NEGATIVE) {
            std::swap(result(i, 0), result(i, 1));
        }
    }
    return result;
}

Indices delaunay3(Matrix points)
{
    SourceIndices indices;
    const auto input = unique3(points, indices);
    require_volume(input);
    CGAL::Delaunay_triangulation_3<K> t(input.begin(), input.end());
    return tetrahedra(t, indices, [](auto v) { return v->point(); });
}

Indices regular3(Matrix points, Matrix weights)
{
    validate(points, 3);
    validate(weights, 1);
    if (weights.rows() != points.rows()) {
        throw std::invalid_argument("Expected one weight per point");
    }
    SourceIndices indices;
    for (Eigen::Index i = 0; i < points.rows(); ++i) {
        const Point3 p(points(i, 0), points(i, 1), points(i, 2));
        const auto [it, inserted] = indices.emplace(p, static_cast<int>(i));
        if (!inserted && weights(i, 0) > weights(it->second, 0)) {
            it->second = static_cast<int>(i);
        }
    }
    std::vector<K::Weighted_point_3> sites;
    for (const auto& [p, i] : indices) {
        sites.emplace_back(p, weights(i, 0));
    }
    CGAL::Regular_triangulation_3<K> t(sites.begin(), sites.end());
    return tetrahedra(t, indices, [](auto v) { return v->point().point(); });
}
} // namespace

NB_MODULE(_point_geometry, m)
{
    m.def("hull2", &hull2, "points"_a);
    m.def("hull3", [](Matrix points) { return hull3_faces(points, false); }, "points"_a);
    m.def("coplanar_hull3", [](Matrix points) { return hull3_faces(points, true); }, "points"_a);
    m.def("delaunay3", &delaunay3, "points"_a);
    m.def("regular3", &regular3, "points"_a, "weights"_a);
}
