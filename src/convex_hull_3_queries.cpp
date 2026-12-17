// CGAL 专用凸集相交：点集、已验证凸面图与可复用的原生凸包层级。
#include "convex_hull_3_common.h"

#include <CGAL/Convex_hull_3/do_intersect.h>
#include <CGAL/Convex_hull_hierarchy_3.h>
#include <memory>

namespace spatial_hull {
namespace {
bool intersects_points(const Rows& left, const Rows& right)
{
    const auto a = read_points(left);
    const auto b = read_points(right);
    if (a.empty() || b.empty()) return false;
    return CGAL::Convex_hull_3::do_intersect(a, b);
}

bool intersects_meshes(const Rows& left, const Triangles& left_f, const Rows& right, const Triangles& right_f)
{
    const Mesh a = checked_convex_surface(left, left_f);
    const Mesh b = checked_convex_surface(right, right_f);
    return CGAL::Convex_hull_3::do_intersect(a, b);
}

// 由类持有层级（含各层网格和属性映射），不泄漏对外部输入数组的引用。
class ConvexHullHierarchy {
    using Native = CGAL::Convex_hull_hierarchy_3<Mesh>;
    const Sites sites_;
    std::unique_ptr<Native> hierarchy_;

public:
    explicit ConvexHullHierarchy(const Rows& rows) : sites_(rows)
    {
        if (rank(sites_.points) != 3) {
            throw std::invalid_argument("Convex hull hierarchy needs points spanning a 3D volume");
        }
        Mesh base;
        CGAL::convex_hull_3(sites_.points.begin(), sites_.points.end(), base);
        hierarchy_ = std::make_unique<Native>(base, CGAL::parameters::compute_convex_hull(false).random_seed(0));
    }

    bool intersects(const ConvexHullHierarchy& other) const
    {
        return CGAL::Convex_hull_3::do_intersect(*hierarchy_, *other.hierarchy_);
    }

    Eigen::VectorXi get_support_indices(const Rows& dirs) const
    {
        const auto directions = read_directions(dirs);
        Eigen::VectorXi result(directions.size());
        for (std::size_t i = 0; i < directions.size(); ++i) {
            const auto vertex = hierarchy_->extreme_vertex_3(directions[i]);
            result(i) = sites_.source.at(hierarchy_->mesh().point(vertex));
        }
        return result;
    }
};
} // namespace

void bind_queries(nb::module_& m)
{
    m.def("intersects_points", &intersects_points, "left"_a, "right"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("intersects_meshes", &intersects_meshes, "left"_a, "left_f"_a.noconvert(), "right"_a,
          "right_f"_a.noconvert(), nb::call_guard<nb::gil_scoped_release>());
    // 实例查询保留 GIL，不依赖精确核惰性缓存的同对象并发实现细节。
    nb::class_<ConvexHullHierarchy>(m, "ConvexHullHierarchy")
        .def(nb::init<const Rows&>(), "points"_a)
        .def("intersects", &ConvexHullHierarchy::intersects, "other"_a)
        .def("get_support_indices", &ConvexHullHierarchy::get_support_indices, "directions"_a);
}
} // namespace spatial_hull
