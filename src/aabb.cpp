// CGAL 三角面 AABB 树：保留输入面号，支持重复的最近点与线段查询。
#include "repair_soup.h"
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_traits_2.h>
#include <CGAL/AABB_segment_primitive_2.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_triangle_primitive_3.h>
#include <CGAL/squared_distance_3.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/vector.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <optional>
#include <type_traits>
#include <unordered_set>
#include <variant>

namespace {
using Kernel = compas::Kernel;
using Point = compas::Point;
using Triangle = Kernel::Triangle_3;
using Index = std::vector<Triangle>::const_iterator;
using Primitive = CGAL::AABB_triangle_primitive_3<Kernel, Index>;
using Tree = CGAL::AABB_tree<CGAL::AABB_traits_3<Kernel, Primitive>>;
using PointsMatrix = Eigen::Ref<const compas::RowMatrixXd>;
using FacesMatrix = Eigen::Ref<const compas::RowMatrixXi>;

// 校验查询数据后才进入 CGAL 几何运算。
void check_points(PointsMatrix points)
{
    if (points.cols() != 3 || !points.allFinite())
        throw std::invalid_argument("query points must be finite and have shape (N, 3)");
}

Point to_point(PointsMatrix points, Eigen::Index i)
{
    return Point(points(i, 0), points(i, 1), points(i, 2));
}

class TriangleAABBTree {
    // Tree 的面 ID 是 triangles 的迭代器；成员生命周期顺序不可交换。
    std::vector<Triangle> triangles;
    Tree tree;

    using Distance_hint = Tree::Point_and_primitive_id;
    using Closest_result = std::tuple<compas::RowMatrixXd, Eigen::VectorXi, Eigen::VectorXd>;

    Distance_hint face_corner(int face, int corner) const
    {
        if (face < 0 || static_cast<std::size_t>(face) >= triangles.size() || corner < 0 || corner >= 3)
            throw std::invalid_argument("Expected a valid original face index and triangle corner 0..2");
        const auto id = triangles.cbegin() + face;
        // Exact original vertex, not a caller-supplied approximation to the surface.
        return {id->vertex(corner), id};
    }

public:
    TriangleAABBTree(const TriangleAABBTree&) = delete;
    TriangleAABBTree& operator=(const TriangleAABBTree&) = delete;

    TriangleAABBTree(PointsMatrix vertices, FacesMatrix faces)
        : TriangleAABBTree(vertices, faces, true, compas::RowMatrixXi(0,2))
    {}

    TriangleAABBTree(PointsMatrix vertices, FacesMatrix faces, bool accelerate, FacesMatrix samples)
    {
        if (samples.cols() != 2 || (!accelerate && samples.rows()))
            throw std::invalid_argument("Custom face corners require distance acceleration");
        auto [points, indices] = sindre_repair::read_soup(vertices, faces);
        if (indices.empty())
            throw std::invalid_argument("AABB tree requires at least one triangle");
        triangles.reserve(indices.size());
        for (const auto& row : indices) {
            Triangle triangle(points[row[0]], points[row[1]], points[row[2]]);
            if (triangle.is_degenerate())
                throw std::invalid_argument("AABB tree does not accept degenerate triangles");
            triangles.push_back(triangle);
        }
        std::vector<Distance_hint> custom;
        custom.reserve(samples.rows());
        for (Eigen::Index i = 0; i < samples.rows(); ++i)
            custom.push_back(face_corner(samples(i,0), samples(i,1)));
        tree.insert(triangles.cbegin(), triangles.cend());
        tree.build();
        if (!accelerate)
            tree.do_not_accelerate_distance_queries();
        else if (!(custom.empty() ? tree.accelerate_distance_queries()
                                  : tree.accelerate_distance_queries(custom.cbegin(), custom.cend())))
            throw std::runtime_error("Could not accelerate AABB distance queries");
    }

private:
    // 最近点、原输入面号与平方距离分别返回。
    Closest_result closest_impl(PointsMatrix points, const FacesMatrix* hints) const
    {
        check_points(points);
        compas::RowMatrixXd xyz(points.rows(), 3);
        Eigen::VectorXi ids(points.rows());
        Eigen::VectorXd distances(points.rows());
        for (Eigen::Index i = 0; i < points.rows(); ++i) {
            const Point query = to_point(points, i);
            const auto hit = hints
                ? tree.closest_point_and_primitive(query, face_corner((*hints)(i,0), (*hints)(i,1)))
                : tree.closest_point_and_primitive(query);
            xyz.row(i) << CGAL::to_double(hit.first.x()), CGAL::to_double(hit.first.y()), CGAL::to_double(hit.first.z());
            ids(i) = static_cast<int>(hit.second - triangles.cbegin());
            distances(i) = CGAL::to_double(CGAL::squared_distance(query, hit.first));
        }
        if (!xyz.allFinite() || !distances.allFinite())
            throw std::overflow_error("AABB distance query produced a nonfinite result");
        return {std::move(xyz), std::move(ids), std::move(distances)};
    }

public:
    Closest_result closest(PointsMatrix points) const { return closest_impl(points, nullptr); }

    Closest_result closest_with_face_corners(PointsMatrix points, FacesMatrix hints) const
    {
        if (hints.cols() != 2 || hints.rows() != points.rows())
            throw std::invalid_argument("Expected one (face index, corner) pair per query point");
        return closest_impl(points, &hints);
    }

    // 最近交点也可能为共面重合线段，保留几何及输入面索引。
    using HitGeometry = std::tuple<int, compas::RowMatrixXd>;
    using RayHit = std::optional<HitGeometry>;

    template <typename Hit>
    HitGeometry intersection_geometry(const Hit& hit, const Point& a) const
    {
        const auto* point = std::get_if<Point>(&hit.first);
        const auto* segment = std::get_if<Kernel::Segment_3>(&hit.first);
        if (!point && !segment)
            throw std::runtime_error("Unexpected CGAL AABB intersection geometry");
        compas::RowMatrixXd xyz(point ? 1 : 2, 3);
        const auto write = [&](Eigen::Index row, const Point& p) {
            xyz.row(row) << CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z());
        };
        if (point) {
            write(0, *point);
        } else {
            const auto source = segment->source();
            const auto target = segment->target();
            const bool reverse = Kernel().compare_distance_3_object()(a, source, target) == CGAL::LARGER;
            write(0, reverse ? target : source);
            write(1, reverse ? source : target);
        }
        if (!xyz.allFinite())
            throw std::overflow_error("AABB query produced a nonfinite result");
        return std::tuple{static_cast<int>(hit.second - triangles.cbegin()), std::move(xyz)};
    }

    template <bool Geometry>
    auto any_ray_intersections(PointsMatrix origins, PointsMatrix through) const
    {
        check_points(origins);
        check_points(through);
        if (origins.rows() != through.rows())
            throw std::invalid_argument("ray arrays must have matching lengths");
        using Result = std::conditional_t<Geometry, RayHit, std::optional<int>>;
        std::vector<Result> result(static_cast<std::size_t>(origins.rows()));
        for (Eigen::Index i = 0; i < origins.rows(); ++i) {
            const Point a = to_point(origins, i);
            const Point b = to_point(through, i);
            if (a == b || !(through.row(i) - origins.row(i)).allFinite())
                throw std::invalid_argument("ray points must define a nonzero finite direction");
            const Kernel::Ray_3 ray(a, b);
            auto& item = result[static_cast<std::size_t>(i)];
            if constexpr (Geometry) {
                const auto hit = tree.any_intersection(ray);
                if (hit)
                    item = intersection_geometry(*hit, a);
            } else {
                const auto hit = tree.any_intersected_primitive(ray);
                if (hit)
                    item = static_cast<int>(*hit - triangles.cbegin());
            }
        }
        return result;
    }

    std::vector<RayHit> first_ray_intersections(
        PointsMatrix origins, PointsMatrix through, const std::vector<int>& skip_face_indices) const
    {
        check_points(origins);
        check_points(through);
        if (origins.rows() != through.rows())
            throw std::invalid_argument("ray arrays must have matching lengths");

        // 原始面号与 triangles 一一对应；只建立显式排除集合。
        std::unordered_set<int> skipped;
        for (int id : skip_face_indices) {
            if (id < 0 || static_cast<std::size_t>(id) >= triangles.size())
                throw std::invalid_argument("skip_face_indices contains an out-of-range face index");
            skipped.insert(id);
        }
        const auto skip = [&](const Index& primitive) {
            return skipped.contains(static_cast<int>(primitive - triangles.cbegin()));
        };
        std::vector<RayHit> result(static_cast<std::size_t>(origins.rows()));
        for (Eigen::Index i = 0; i < origins.rows(); ++i) {
            const Point a = to_point(origins, i);
            const Point b = to_point(through, i);
            if (a == b || !(through.row(i) - origins.row(i)).allFinite())
                throw std::invalid_argument("ray points must define a nonzero finite direction");
            const Kernel::Ray_3 ray(a, b);
            const auto hit = skipped.empty() ? tree.first_intersection(ray) : tree.first_intersection(ray, skip);
            if (!hit)
                continue;

            result[static_cast<std::size_t>(i)] = intersection_geometry(*hit, a);
        }
        return result;
    }

    template<class Query>
    std::vector<std::vector<HitGeometry>> all_intersection_geometry(PointsMatrix start, PointsMatrix end) const
    {
        check_points(start);
        check_points(end);
        if (start.rows() != end.rows())
            throw std::invalid_argument(std::is_same_v<Query, Kernel::Ray_3>
                ? "ray points must have matching lengths" : "segment endpoints must have matching lengths");
        using Hit = typename Tree::Intersection_and_primitive_id<Query>::Type;
        std::vector<std::vector<HitGeometry>> result(static_cast<std::size_t>(start.rows()));
        for (Eigen::Index i = 0; i < start.rows(); ++i) {
            const Point a = to_point(start, i);
            const Point b = to_point(end, i);
            if (a == b)
                throw std::invalid_argument(std::is_same_v<Query, Kernel::Ray_3>
                    ? "ray direction must be nonzero" : "segment endpoints must differ");
            std::vector<Hit> hits;
            tree.all_intersections(Query(a, b), std::back_inserter(hits));
            auto& geometry = result[static_cast<std::size_t>(i)];
            geometry.reserve(hits.size());
            for (const auto& hit : hits)
                geometry.push_back(intersection_geometry(hit, a));
            std::sort(geometry.begin(), geometry.end(), [](const auto& lhs, const auto& rhs) {
                return std::get<0>(lhs) < std::get<0>(rhs);
            });
        }
        return result;
    }

    // 每条线段返回排序后的原输入面索引，不推断实体内外。
    std::vector<std::vector<int>> intersected_faces(PointsMatrix start, PointsMatrix end) const
    {
        check_points(start);
        check_points(end);
        if (start.rows() != end.rows())
            throw std::invalid_argument("segment endpoints must have matching lengths");
        std::vector<std::vector<int>> result(static_cast<std::size_t>(start.rows()));
        for (Eigen::Index i = 0; i < start.rows(); ++i) {
            const Point a = to_point(start, i);
            const Point b = to_point(end, i);
            if (a == b)
                throw std::invalid_argument("segment endpoints must differ");
            std::vector<Index> hits;
            tree.all_intersected_primitives(Kernel::Segment_3(a, b), std::back_inserter(hits));
            auto& ids = result[static_cast<std::size_t>(i)];
            ids.reserve(hits.size());
            for (const auto hit : hits)
                ids.push_back(static_cast<int>(hit - triangles.cbegin()));
            std::sort(ids.begin(), ids.end());
        }
        return result;
    }
};

// 二维线段使用原生二维 traits，输入顺序即 primitive 编号。
class SegmentAABBTree2 {
    using Segment = Kernel::Segment_2;
    using Index2 = std::vector<Segment>::const_iterator;
    using Primitive2 = CGAL::AABB_segment_primitive_2<Kernel, Index2>;
    std::vector<Segment> segments;
    CGAL::AABB_tree<CGAL::AABB_traits_2<Kernel, Primitive2>> tree;

    static void validate(PointsMatrix start, PointsMatrix end)
    {
        if (start.cols() != 2 || end.cols() != 2 || start.rows() != end.rows() ||
            !start.allFinite() || !end.allFinite())
            throw std::invalid_argument("expected matching finite segment endpoints with shape (N, 2)");
    }

    static Segment make_segment(PointsMatrix start, PointsMatrix end, Eigen::Index i)
    {
        const Kernel::Point_2 a(start(i, 0), start(i, 1)), b(end(i, 0), end(i, 1));
        if (a == b)
            throw std::invalid_argument("segment endpoints must differ");
        return Segment(a, b);
    }

public:
    SegmentAABBTree2(PointsMatrix start, PointsMatrix end)
    {
        validate(start, end);
        if (start.rows() == 0)
            throw std::invalid_argument("at least one segment is required");
        segments.reserve(static_cast<std::size_t>(start.rows()));
        for (Eigen::Index i = 0; i < start.rows(); ++i)
            segments.push_back(make_segment(start, end, i));
        tree.insert(segments.cbegin(), segments.cend());
        tree.build();
    }

    std::vector<std::vector<std::size_t>> intersected_segments(PointsMatrix start, PointsMatrix end) const
    {
        validate(start, end);
        std::vector<std::vector<std::size_t>> result(static_cast<std::size_t>(start.rows()));
        for (Eigen::Index i = 0; i < start.rows(); ++i) {
            std::vector<Index2> hits;
            tree.all_intersected_primitives(make_segment(start, end, i), std::back_inserter(hits));
            auto& ids = result[static_cast<std::size_t>(i)];
            ids.reserve(hits.size());
            for (auto hit : hits)
                ids.push_back(static_cast<std::size_t>(hit - segments.cbegin()));
            std::sort(ids.begin(), ids.end());
        }
        return result;
    }
};
}

NB_MODULE(_aabb, m) {
    nb::class_<SegmentAABBTree2>(m, "SegmentAABBTree2")
        .def(nb::init<PointsMatrix, PointsMatrix>(), "start"_a, "end"_a)
        .def("intersected_segments", &SegmentAABBTree2::intersected_segments, "start"_a, "end"_a);
    nb::class_<TriangleAABBTree>(m, "TriangleAABBTree")
        .def(nb::init<PointsMatrix, FacesMatrix>(), "vertices"_a, "faces"_a)
        .def(nb::init<PointsMatrix, FacesMatrix, bool, FacesMatrix>(), "vertices"_a, "faces"_a,
             "accelerate_distances"_a, "distance_samples"_a)
        .def("closest", &TriangleAABBTree::closest, "points"_a)
        .def("closest_with_face_corners", &TriangleAABBTree::closest_with_face_corners, "points"_a, "hints"_a)
        .def("segment_intersection_geometry", &TriangleAABBTree::all_intersection_geometry<Kernel::Segment_3>,
             "start"_a, "end"_a)
        .def("all_ray_intersections", &TriangleAABBTree::all_intersection_geometry<Kernel::Ray_3>,
             "origins"_a, "through"_a)
        .def("intersected_faces", &TriangleAABBTree::intersected_faces, "start"_a, "end"_a)
        .def("any_ray_intersections", &TriangleAABBTree::any_ray_intersections<true>, "origins"_a, "through"_a)
        .def("any_ray_intersected_faces", &TriangleAABBTree::any_ray_intersections<false>, "origins"_a, "through"_a)
        .def("first_ray_intersections", &TriangleAABBTree::first_ray_intersections,
             "origins"_a, "through"_a, "skip_face_indices"_a = std::vector<int>{});
}
