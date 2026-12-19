// 封闭网格点分类及给定误差上界的表面距离。
#include "checked_mesh_query.h"
#include <CGAL/Side_of_triangle_mesh.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/Polygon_mesh_processing/distance.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <cmath>
#include <utility>

namespace {
using namespace mesh_query;
namespace PMP = CGAL::Polygon_mesh_processing;

Mesh closed_surface(VRef v, FRef f)
{
    auto mesh = make_query_mesh(v, f);
    if (mesh.number_of_faces() == 0 || !CGAL::is_closed(mesh)) {
        throw std::invalid_argument("Point classification requires a closed triangle surface");
    }
    if (PMP::does_self_intersect(mesh)) {
        throw std::invalid_argument("Point classification requires a surface without self-intersections");
    }
    return mesh;
}

class ClosedMeshClassifier {
    Mesh mesh_;
    CGAL::Side_of_triangle_mesh<Mesh, compas::Kernel> side_;
public:
    ClosedMeshClassifier(VRef vertices, FRef faces)
        : mesh_(closed_surface(vertices, faces)), side_(mesh_) {}
    ClosedMeshClassifier(const ClosedMeshClassifier&) = delete;
    ClosedMeshClassifier& operator=(const ClosedMeshClassifier&) = delete;

    compas::RowMatrixXi classify(VRef queries) const
    {
        if (queries.cols() != 3 || !queries.allFinite()) {
            throw std::invalid_argument("Expected finite Nx3 query points");
        }
        compas::RowMatrixXi result(queries.rows(), 1);
        for (Eigen::Index i = 0; i < queries.rows(); ++i) {
            const auto side = side_(compas::Point(queries(i,0), queries(i,1), queries(i,2)));
            result(i,0) = side == CGAL::ON_BOUNDED_SIDE ? 1 : (side == CGAL::ON_BOUNDARY ? 0 : -1);
        }
        return result;
    }
};

// 两种 Hausdorff 查询使用相同的输入约束，不静默丢弃退化面。
std::pair<Mesh, Mesh> hausdorff_surfaces(VRef va, FRef fa, VRef vb, FRef fb, double error)
{
    if (!std::isfinite(error) || error <= 0) {
        throw std::invalid_argument("error_bound must be finite and positive");
    }
    auto a = make_query_mesh(va, fa);
    auto b = make_query_mesh(vb, fb);
    if (a.number_of_faces() == 0 || b.number_of_faces() == 0) {
        throw std::invalid_argument("Hausdorff distance requires nonempty triangle surfaces");
    }
    return {std::move(a), std::move(b)};
}

double hausdorff(VRef va, FRef fa, VRef vb, FRef fb, double error, bool symmetric)
{
    const auto [a, b] = hausdorff_surfaces(va, fa, vb, fb, error);
    const double d = symmetric
        ? PMP::bounded_error_symmetric_Hausdorff_distance<CGAL::Sequential_tag>(a, b, error)
        : PMP::bounded_error_Hausdorff_distance<CGAL::Sequential_tag>(a, b, error);
    if (!std::isfinite(d) || d < 0.0) throw std::runtime_error("CGAL did not return a finite distance");
    return d;
}
bool hausdorff_larger(VRef va, FRef fa, VRef vb, FRef fb,
                      double distance_bound, double error, bool symmetric)
{
    // CGAL 对非正阈值直接返回 true；正阈值还必须能安全平方。
    const double squared_bound = distance_bound * distance_bound;
    if (!std::isfinite(distance_bound) || distance_bound <= 0 ||
        !std::isfinite(squared_bound) || squared_bound == 0) {
        throw std::invalid_argument("distance_bound must be finite and positive with a representable square");
    }
    const double squared_error = error * error;
    if (!std::isfinite(squared_error) || squared_error == 0) {
        throw std::invalid_argument("error_bound must have a representable positive square");
    }
    const auto [a, b] = hausdorff_surfaces(va, fa, vb, fb, error);
    return PMP::is_Hausdorff_distance_larger<CGAL::Sequential_tag>(
        a, b, distance_bound, error, CGAL::parameters::use_one_sided_hausdorff(!symmetric));
}
} // namespace

NB_MODULE(_mesh_query_native, m)
{
    nb::class_<ClosedMeshClassifier>(m, "ClosedMeshClassifier")
        .def(nb::init<VRef, FRef>(), "vertices"_a, "faces"_a)
        .def("classify", &ClosedMeshClassifier::classify, "points"_a);
    m.def("hausdorff", &hausdorff, "vertices_a"_a, "faces_a"_a, "vertices_b"_a, "faces_b"_a,
          "error_bound"_a, "symmetric"_a);
    m.def("hausdorff_larger", &hausdorff_larger, "vertices_a"_a, "faces_a"_a,
          "vertices_b"_a, "faces_b"_a, "distance_bound"_a, "error_bound"_a, "symmetric"_a);
}
