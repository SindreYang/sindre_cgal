// 动态三维 Delaunay 凸包：原生插入、删除和边界面图，稳定 int32 点号。
#include "compas.h"

#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/convex_hull_3_to_face_graph.h>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

namespace {
using K = compas::Kernel;
using Point = K::Point_3;
using Delaunay = CGAL::Delaunay_triangulation_3<K>;
using Handle = Delaunay::Vertex_handle;
using Matrix = compas::RowMatrixXd;
using Triangles = compas::RowMatrixXi;

class DynamicHull {
    Delaunay triangulation_;
    std::vector<Handle> handles_;
    std::map<Point, int, K::Less_xyz_3> source_;

public:
    explicit DynamicHull(const Matrix& rows) { insert(rows); }

    // 保留 GIL，使同一实例上的更新、查询不会并行访问原生剖分。
    Eigen::VectorXi insert(const Matrix& rows)
    {
        const auto remaining = static_cast<std::size_t>((std::numeric_limits<int>::max)()) - handles_.size();
        if (rows.cols() != 3 || !rows.allFinite() || static_cast<std::size_t>(rows.rows()) > remaining) {
            throw std::invalid_argument("Expected finite Nx3 points within remaining int32 point IDs");
        }
        std::vector<Point> batch;
        batch.reserve(rows.rows());
        std::set<Point, K::Less_xyz_3> seen;
        for (Eigen::Index i = 0; i < rows.rows(); ++i) {
            const Point point(rows(i, 0), rows(i, 1), rows(i, 2));
            if (source_.contains(point) || !seen.insert(point).second) {
                throw std::invalid_argument("Duplicate coordinate in dynamic Delaunay hull insertion");
            }
            batch.push_back(point);
        }

        Eigen::VectorXi inserted(rows.rows());
        if (handles_.capacity() - handles_.size() < batch.size()) {
            const auto cap = (std::min)(remaining, (std::max)(handles_.size(), batch.size()));
            handles_.reserve(handles_.size() + cap);
        }
        for (std::size_t i = 0; i < batch.size(); ++i) {
            const auto id = static_cast<int>(handles_.size());
            const auto handle = triangulation_.insert(batch[i]);
            handles_.push_back(handle);
            source_.emplace(batch[i], id);
            inserted(i) = id;
        }
        return inserted;
    }

    void remove(const Eigen::VectorXi& ids)
    {
        std::set<int> seen;
        for (int i : ids) {
            if (i < 0 || static_cast<std::size_t>(i) >= handles_.size() ||
                handles_[i] == Handle() || !seen.insert(i).second) {
                throw std::invalid_argument("Unknown, removed or repeated dynamic hull point ID");
            }
        }
        for (int i : ids) {
            const Handle vertex = handles_[i];
            const Point point = vertex->point();
            triangulation_.remove(vertex);
            source_.erase(point);
            handles_[i] = Handle();
        }
    }

    int dimension() const { return triangulation_.dimension(); }

    std::tuple<Eigen::VectorXi, Matrix> sites() const
    {
        Eigen::VectorXi ids(source_.size());
        Matrix points(source_.size(), 3);
        Eigen::Index row = 0;
        for (std::size_t i = 0; i < handles_.size(); ++i) {
            if (handles_[i] == Handle()) continue;
            ids(row) = static_cast<int>(i);
            const Point& p = handles_[i]->point();
            points.row(row++) << p.x(), p.y(), p.z();
        }
        return {std::move(ids), std::move(points)};
    }

    Triangles get_faces() const
    {
        if (triangulation_.dimension() != 3) return Triangles(0, 3);
        compas::Mesh hull;
        CGAL::convex_hull_3_to_face_graph(triangulation_, hull);
        if (hull.number_of_faces() < 4 || !CGAL::is_closed(hull) || !CGAL::is_triangle_mesh(hull)) {
            throw std::runtime_error("CGAL Delaunay hull did not form a closed triangle mesh");
        }
        const auto cell = triangulation_.finite_cells_begin();
        Triangles faces(hull.number_of_faces(), 3);
        Eigen::Index row = 0;
        for (const auto face : hull.faces()) {
            const auto h = hull.halfedge(face), n = hull.next(h);
            const Point &a = hull.point(hull.target(h)), &b = hull.point(hull.target(n)),
                        &c = hull.point(hull.target(hull.next(n)));
            std::array<int, 3> f = {source_.at(a), source_.at(b), source_.at(c)};
            // 任取一个有限四面体的角作精确朝向见证，避免构造舍入质心。
            CGAL::Orientation sign = CGAL::COPLANAR;
            for (int i = 0; i < 4 && sign == CGAL::COPLANAR; ++i) {
                sign = CGAL::orientation(a, b, c, cell->vertex(i)->point());
            }
            if (sign == CGAL::COPLANAR) throw std::runtime_error("Degenerate triangular Delaunay hull facet");
            if (sign == CGAL::POSITIVE) std::swap(f[1], f[2]);
            faces.row(row++) << f[0], f[1], f[2];
        }
        return faces;
    }
};
} // namespace

NB_MODULE(_dynamic_hull_3, m)
{
    nb::class_<DynamicHull>(m, "DynamicHull")
        .def(nb::init<const Matrix&>(), "points"_a)
        .def("insert", &DynamicHull::insert, "points"_a)
        .def("remove", &DynamicHull::remove, "ids"_a.noconvert())
        .def("get_dimension", &DynamicHull::dimension)
        .def("get_sites", &DynamicHull::sites)
        .def("get_faces", &DynamicHull::get_faces);
}
