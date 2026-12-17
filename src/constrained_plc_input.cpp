// 精确核对 PLC 约束多边形、共面区域及输入交叉，不私自修补数据。
#include "constrained_plc_input.h"
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Polygon_mesh_processing/polygon_soup_self_intersections.h>
#include <CGAL/Projection_traits_3.h>
#include <numeric>
#include <set>

namespace constrained_plc {
using namespace tri3;

using Plane = K::Plane_3;
using Side = std::pair<std::size_t, std::size_t>;

ValidatedInput validate(const Rows& rows, const Indices& indices, const Indices& starts, const Indices& patches)
{
    check_rows(rows);
    if (rows.rows() < 4 || starts.size() < 2 || starts(0) != 0 || starts(starts.size() - 1) != indices.size() ||
        (patches.size() && patches.size() != starts.size() - 1) ||
        indices.size() >= (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected a three-dimensional point set and nonempty PLC polygon rows");
    }
    const double limit = std::sqrt((std::numeric_limits<double>::max)()) / 128.;
    if (rows.cwiseAbs().maxCoeff() > limit)
        throw std::overflow_error("PLC coordinates exceed the safe range for CGAL conversions");

    std::vector<Point> points;
    std::set<Point, K::Less_xyz_3> unique;
    points.reserve(rows.rows());
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        const Point p = point(rows.row(i));
        if (!unique.insert(p).second) throw std::invalid_argument("Coincident PLC input sites");
        points.push_back(p);
    }
    const auto c = std::find_if(points.begin() + 2, points.end(), [&](const Point& p) {
        return !CGAL::collinear(points[0], points[1], p);
    });
    if (c == points.end() || std::all_of(points.begin(), points.end(), [&](const Point& p) {
            return CGAL::coplanar(points[0], points[1], *c, p);
        })) throw std::invalid_argument("PLC input sites must span three dimensions");

    ValidatedInput result;
    std::vector<Plane> planes;
    result.faces.reserve(starts.size() - 1);
    for (Eigen::Index i = 0; i + 1 < starts.size(); ++i) {
        const int a = starts(i), b = starts(i + 1);
        if (a < 0 || b > indices.size() || b < a || b - a < 3)
            throw std::invalid_argument("Invalid PLC polygon offset or fewer than three corners");
        std::vector<std::size_t> face;
        std::vector<Point> ring;
        std::set<int> seen;
        for (int j = a; j < b; ++j) {
            const int id = indices(j);
            if (id < 0 || id >= rows.rows() || !seen.insert(id).second)
                throw std::invalid_argument("Invalid or repeated PLC corner ID");
            face.push_back(static_cast<std::size_t>(id));
            ring.push_back(points[id]);
        }
        const auto r = std::find_if(ring.begin() + 2, ring.end(), [&](const Point& p) {
            return !CGAL::collinear(ring[0], ring[1], p);
        });
        if (r == ring.end()) throw std::invalid_argument("Degenerate PLC polygon");
        const Plane plane(ring[0], ring[1], *r);
        if (!std::all_of(ring.begin(), ring.end(), [&](const Point& p) { return plane.has_on(p); }))
            throw std::invalid_argument("PLC polygon is not planar");
        const CGAL::Projection_traits_3<K> project(plane.orthogonal_vector());
        if (!CGAL::is_simple_2(ring.begin(), ring.end(), project))
            throw std::invalid_argument("PLC polygon is not simple");
        result.faces.push_back(std::move(face));
        planes.push_back(plane);
    }

    if (patches.size()) {
        std::map<int, std::vector<std::size_t>> groups;
        for (Eigen::Index i = 0; i < patches.size(); ++i) {
            if (patches(i) < 0) throw std::invalid_argument("Patch labels must be nonnegative");
            groups[patches(i)].push_back(static_cast<std::size_t>(i));
        }
        result.patch_numbers.resize(patches.size());
        for (const auto& [label, faces] : groups) {
            const int group = static_cast<int>(result.labels.size());
            result.labels.push_back(label);
            std::map<Side, std::vector<std::size_t>> edges;
            std::map<std::size_t, std::vector<std::size_t>> neighbors;
            std::map<std::size_t, int> boundary;
            const Plane& plane = planes[faces.front()];
            for (const auto id : faces) {
                result.patch_numbers[id] = group;
                const auto& ring = result.faces[id];
                for (std::size_t j = 0; j < ring.size(); ++j) {
                    const auto a = ring[j], b = ring[(j + 1) % ring.size()];
                    if (!plane.has_on(points[a])) throw std::invalid_argument("Faces sharing a PLC patch must be coplanar");
                    edges[(std::minmax)(a, b)].push_back(id);
                }
            }
            for (const auto& [e, incidence] : edges) {
                if (incidence.size() == 1) { ++boundary[e.first]; ++boundary[e.second]; }
                else if (incidence.size() == 2) {
                    neighbors[incidence[0]].push_back(incidence[1]);
                    neighbors[incidence[1]].push_back(incidence[0]);
                } else throw std::invalid_argument("PLC patch must have a manifold polygonal boundary");
            }
            if (boundary.empty() || std::any_of(boundary.begin(), boundary.end(), [](const auto& v) {
                    return v.second != 2;
                })) throw std::invalid_argument("PLC patch requires proper boundary loops");
            std::set<std::size_t> visited{faces.front()};
            std::vector<std::size_t> queue{faces.front()};
            for (std::size_t i = 0; i < queue.size(); ++i)
                for (const auto n : neighbors[queue[i]])
                    if (visited.insert(n).second) queue.push_back(n);
            if (visited.size() != faces.size()) throw std::invalid_argument("Faces sharing a PLC patch must be connected");
        }
    } else {
        result.labels.resize(result.faces.size());
        std::iota(result.labels.begin(), result.labels.end(), 0);
    }
    if (CGAL::Polygon_mesh_processing::does_polygon_soup_self_intersect(points, result.faces))
        throw std::invalid_argument("PLC polygons have self-intersections");
    return result;
}
} // namespace constrained_plc
