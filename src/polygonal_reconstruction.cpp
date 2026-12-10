// 已标注的平面点簇经 CGAL 候选面和 GLPK 混合整数规划重建闭合多边形表面。
#include "compas.h"
#include <CGAL/GLPK_mixed_integer_program_traits.h>
#include <CGAL/Polygonal_surface_reconstruction.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/property_map.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

#if GLP_MAJOR_VERSION != 5 || GLP_MINOR_VERSION != 0
#error "This opt-in reconstruction module requires GLPK 5.0 headers."
#endif

namespace {
using K = compas::Kernel;
using P = K::Point_3;
using V = K::Vector_3;
using Point = std::tuple<P, V, int>;
using Matrix = compas::RowMatrixXd;
using Ids = Eigen::VectorXi;

std::tuple<Matrix, Ids, Ids> reconstruct(const Matrix& xyz, const Matrix& normals, const Ids& labels)
{
    if (std::string(glp_version()) != "5.0")
        throw std::runtime_error("The linked GLPK library must be 5.0");
    if (xyz.cols() != 3 || normals.cols() != 3 || xyz.rows() != normals.rows() ||
        xyz.rows() != labels.size() || xyz.rows() < 12 || xyz.rows() > 200000 ||
        !xyz.allFinite() || !normals.allFinite())
        throw std::invalid_argument("Expected 12 to 200000 finite 3D points, normals and one label per point");

    // 用有界数值范围生成候选；输出恢复输入坐标，不改变平面角度。
    double scale = 0;
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        if (labels(i) < -1) throw std::invalid_argument("Only -1 represents an unassigned point");
        if (labels(i) >= 0) scale = (std::max)(scale, xyz.row(i).cwiseAbs().maxCoeff());
    }
    if (scale == 0) throw std::invalid_argument("Assigned point cloud has no spatial extent");
    Eigen::RowVector3d low = Eigen::RowVector3d::Constant(1);
    Eigen::RowVector3d high = Eigen::RowVector3d::Constant(-1);
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        if (labels(i) < 0) continue;
        for (int k = 0; k < 3; ++k) {
            const double coordinate = xyz(i, k) / scale;
            low(k) = (std::min)(low(k), coordinate);
            high(k) = (std::max)(high(k), coordinate);
        }
    }
    const double extent = (high-low).maxCoeff();
    if (!(extent >= 1e-12)) throw std::invalid_argument("Point cloud span is too small relative to its coordinates");

    std::vector<Point> samples;
    std::map<int, std::vector<P>> patches;
    std::vector<P> assigned;
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        const int label = labels(i);
        if (label < 0) continue;
        Eigen::RowVector3d n = normals.row(i);
        const double length = n.cwiseAbs().maxCoeff();
        if (length == 0) throw std::invalid_argument("Assigned point has a zero normal");
        for (int k = 0; k < 3; ++k) n(k) /= length;
        n.normalize();
        const auto normalized = [&](int k) { return (xyz(i, k) / scale - low(k)) / extent; };
        const P p(normalized(0), normalized(1), normalized(2));
        samples.emplace_back(p, V(n(0), n(1), n(2)), label);
        patches[label].push_back(p);
        assigned.push_back(p);
        if (patches.size() > 24) throw std::invalid_argument("At most 24 planar patches are supported");
    }
    if (patches.size() < 4) throw std::invalid_argument("At least four planar patches are required");
    const auto span = [](const std::vector<P>& points) {
        const auto& p = points.front();
        auto q = std::find_if(points.begin(), points.end(), [&](const P& x) { return p != x; });
        if (q == points.end()) return 0;
        auto r = std::find_if(points.begin(), points.end(), [&](const P& x) { return !CGAL::collinear(p, *q, x); });
        if (r == points.end()) return 1;
        return std::any_of(points.begin(), points.end(), [&](const P& x) { return !CGAL::coplanar(p, *q, *r, x); }) ? 3 : 2;
    };
    if (span(assigned) != 3) throw std::invalid_argument("Assigned points do not span 3D");
    for (const auto& [label, group] : patches) {
        if (group.size() < 3 || span(group) < 2)
            throw std::invalid_argument("Collinear or undersampled planar patch: " + std::to_string(label));
    }

    // 这里只调用真实重建，禁止把候选面作为成功结果返回。
    CGAL::Polygonal_surface_reconstruction<K> algorithm(
        samples, CGAL::Nth_of_tuple_property_map<0, Point>(),
        CGAL::Nth_of_tuple_property_map<1, Point>(), CGAL::Nth_of_tuple_property_map<2, Point>());
    compas::Mesh mesh;
    if (!algorithm.reconstruct<CGAL::GLPK_mixed_integer_program_traits<double>>(mesh))
        throw std::runtime_error("CGAL polygonal reconstruction failed: " + algorithm.error_message());
    mesh.collect_garbage();
    if (mesh.number_of_faces() == 0 || !CGAL::is_valid_polygon_mesh(mesh) || !CGAL::is_closed(mesh))
        throw std::runtime_error("CGAL did not produce a nonempty closed polygon mesh");

    Matrix vertices(mesh.number_of_vertices(), 3);
    for (auto v : mesh.vertices()) {
        const auto& p = mesh.point(v);
        vertices.row(v.idx()) = (Eigen::RowVector3d(p.x(), p.y(), p.z())*extent+low)*scale;
    }
    if (!vertices.allFinite()) throw std::overflow_error("Reconstructed coordinates exceed float64 range");
    Ids indices(2 * mesh.number_of_edges());
    Ids offsets(mesh.number_of_faces() + 1);
    offsets(0) = 0;
    int count = 0;
    for (auto f : mesh.faces()) {
        for (auto v : vertices_around_face(mesh.halfedge(f), mesh)) indices(count++) = static_cast<int>(v.idx());
        offsets(f.idx()+1) = count;
    }
    if (count != indices.size()) throw std::runtime_error("Incomplete polygon face boundary");
    return {std::move(vertices), std::move(offsets), std::move(indices)};
}
}

NB_MODULE(_polygonal_reconstruction, m)
{
    m.def("reconstruct", &reconstruct, "points"_a, "normals"_a, "plane_labels"_a);
}
