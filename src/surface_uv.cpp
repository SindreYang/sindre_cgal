// 三角曲面数值展平；保留原始顶点索引和面连接。
#include "checked_mesh_query.h"
#include "surface_uv_arap.h"
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Polygon_mesh_processing/border.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Surface_mesh_parameterization/Barycentric_mapping_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Discrete_authalic_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Discrete_conformal_map_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/LSCM_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Mean_value_coordinates_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/parameterize.h>
#include <cmath>
#include <iterator>
#include <limits>

namespace {
using namespace mesh_query;
using Point2 = compas::Kernel::Point_2;
namespace PMP = CGAL::Polygon_mesh_processing;
namespace SMP = CGAL::Surface_mesh_parameterization;

compas::RowMatrixXd parameterize(VRef vertices, FRef faces, const std::string& method, double arap_lambda)
{
    if (method == "arap" && (!std::isfinite(arap_lambda) || arap_lambda < 0.)) {
        throw std::invalid_argument("arap_lambda must be finite and non-negative");
    }
    if (method != "arap" && arap_lambda != 1000.) {
        throw std::invalid_argument("arap_lambda is only available for the arap method");
    }
    auto mesh = make_query_mesh(vertices, faces);
    if (mesh.number_of_faces() == 0) throw std::invalid_argument("Expected a nonempty triangulated disk");
    for (auto v : mesh.vertices()) {
        if (mesh.is_isolated(v)) throw std::invalid_argument("A disk mesh cannot have isolated vertices");
    }
    auto component = mesh.add_property_map<Mesh::Face_index, std::size_t>("f:uv_component", 0).first;
    std::vector<Mesh::Halfedge_index> borders;
    CGAL::extract_boundary_cycles(mesh, std::back_inserter(borders));
    const auto chi = static_cast<Eigen::Index>(mesh.number_of_vertices())
        - static_cast<Eigen::Index>(mesh.number_of_edges()) + static_cast<Eigen::Index>(mesh.number_of_faces());
    if (PMP::connected_components(mesh, component) != 1 || borders.size() != 1 || chi != 1) {
        throw std::invalid_argument("Expected one connected disk with a single boundary; cut the mesh first");
    }
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    auto uv = mesh.add_property_map<Mesh::Vertex_index, Point2>("v:query_uv", Point2(nan, nan)).first;
    const auto border = borders.front();
    SMP::Error_code status;
    if (method == "mean_value") {
        status = SMP::parameterize(mesh, SMP::Mean_value_coordinates_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "tutte") {
        status = SMP::parameterize(mesh, SMP::Barycentric_mapping_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "authalic") {
        status = SMP::parameterize(mesh, SMP::Discrete_authalic_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "conformal") {
        status = SMP::parameterize(mesh, SMP::Discrete_conformal_map_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "lscm") {
        status = SMP::parameterize(mesh, SMP::LSCM_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "arap") {
        status = surface_uv::arap(mesh,border,uv,arap_lambda);
    } else {
        throw std::invalid_argument("Unsupported parameterization method");
    }
    if (status != SMP::OK) {
        throw std::runtime_error(std::string("CGAL parameterization failed: ") + SMP::get_error_message(status));
    }

    compas::RowMatrixXd result(vertices.rows(), 2);
    for (auto v : mesh.vertices()) result.row(v.idx()) << uv[v].x(), uv[v].y();
    if (!result.allFinite()) throw std::runtime_error("Missing or non-finite UV coordinates");
    // 允许整个坐标系镜像，但禁止局部方向不一致或退化面。
    auto sign = CGAL::COLLINEAR;
    for (Eigen::Index i = 0; i < faces.rows(); ++i) {
        const auto point = [&](int j) { return Point2(result(faces(i,j), 0), result(faces(i,j), 1)); };
        const auto orientation = CGAL::orientation(point(0), point(1), point(2));
        if (orientation == CGAL::COLLINEAR || (sign != CGAL::COLLINEAR && orientation != sign)) {
            throw std::runtime_error("Parameterization contains a flipped or degenerate face");
        }
        sign = orientation;
    }
    if (sign == CGAL::CLOCKWISE) result.col(1) *= -1.0;

    // 圆盘三角面同向且边界是简单环，排除自由边界发生跨越或自接触。
    if (method == "arap") {
        std::vector<Point2> outline;
        for (const auto h:CGAL::halfedges_around_face(border,mesh)) {
            const auto i=mesh.source(h).idx();
            outline.emplace_back(result(i,0),result(i,1));
        }
        if (!CGAL::is_simple_2(outline.begin(),outline.end(),compas::Kernel{}))
            throw std::runtime_error("ARAP parameterization contains a self-intersecting boundary");
    }
    return result;
}
} // namespace

NB_MODULE(_surface_uv, m)
{
    m.def("parameterize", &parameterize, "vertices"_a, "faces"_a, "method"_a, "arap_lambda"_a = 1000.);
}
