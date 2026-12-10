// 封闭网格点分类及给定误差上界的表面距离。
#include "checked_mesh_query.h"
#include <CGAL/Side_of_triangle_mesh.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/Polygon_mesh_processing/distance.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <cmath>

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

double hausdorff(VRef va, FRef fa, VRef vb, FRef fb, double error, bool symmetric)
{
    if (!std::isfinite(error) || error <= 0) {
        throw std::invalid_argument("error_bound must be finite and positive");
    }
    const auto a = make_query_mesh(va, fa);
    const auto b = make_query_mesh(vb, fb);
    if (a.number_of_faces() == 0 || b.number_of_faces() == 0) {
        throw std::invalid_argument("Hausdorff distance requires nonempty triangle surfaces");
    }
    const double d = symmetric
        ? PMP::bounded_error_symmetric_Hausdorff_distance<CGAL::Sequential_tag>(a, b, error)
        : PMP::bounded_error_Hausdorff_distance<CGAL::Sequential_tag>(a, b, error);
    if (!std::isfinite(d) || d < 0.0) throw std::runtime_error("CGAL did not return a finite distance");
    return d;
}
} // namespace

NB_MODULE(_mesh_query_native, m)
{
    nb::class_<ClosedMeshClassifier>(m, "ClosedMeshClassifier")
        .def(nb::init<VRef, FRef>(), "vertices"_a, "faces"_a)
        .def("classify", &ClosedMeshClassifier::classify, "points"_a);
    m.def("hausdorff", &hausdorff, "vertices_a"_a, "faces_a"_a, "vertices_b"_a, "faces_b"_a,
          "error_bound"_a, "symmetric"_a);
}
