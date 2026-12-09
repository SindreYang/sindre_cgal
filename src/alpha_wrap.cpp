// CGAL Alpha Wrap：对三角面集合和点集生成水密外壳。
#include "repair_soup.h"
#include <CGAL/alpha_wrap_3.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <cmath>

namespace {
// 同一外壳契约适用于点集和三角面集合。
void check_lengths(double alpha, double offset)
{
    if (!std::isfinite(alpha) || !std::isfinite(offset) || alpha <= 0 || offset <= 0)
        throw std::invalid_argument("alpha and offset must be positive finite lengths");
}

// 拒绝不闭合、非三角或自相交的输出。
void check_wrap(compas::Mesh& output)
{
    if (output.number_of_faces() == 0 || !CGAL::is_closed(output) ||
        !CGAL::is_triangle_mesh(output) ||
        CGAL::Polygon_mesh_processing::does_self_intersect(output))
        throw std::runtime_error("Alpha Wrap did not produce a valid closed triangle mesh");
    output.collect_garbage();
}

// 验证兼容 NumPy 的输出大小与坐标。
std::tuple<compas::RowMatrixXd, compas::RowMatrixXi> export_wrap(compas::Mesh& output)
{
    if (output.number_of_vertices() > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
    output.number_of_faces() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    throw std::overflow_error("Output exceeds int32 indexing");
    auto result = compas::mesh_to_vertices_and_faces(output);
    if (!std::get<0>(result).allFinite())
    throw std::runtime_error("Alpha Wrap produced nonfinite vertices");
    return result;
}

std::tuple<compas::RowMatrixXd, compas::RowMatrixXi> alpha_wrap(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f,
    double alpha, double offset)
{
    check_lengths(alpha, offset);
    auto [points, triangles] = sindre_repair::read_soup(v, f);
    if (triangles.empty())
        throw std::invalid_argument("alpha_wrap requires at least one triangle");
    bool has_area = false;
    for (const auto& t : triangles) {
        if (!CGAL::collinear(points[t[0]], points[t[1]], points[t[2]])) {
            has_area = true;
            break;
        }
    }
    if (!has_area)
        throw std::invalid_argument("alpha_wrap requires at least one nondegenerate triangle");
    compas::Mesh output;
    {
        nb::gil_scoped_release release;
        CGAL::alpha_wrap_3(points, triangles, alpha, offset, output);
        check_wrap(output);
    }
    return export_wrap(output);
}

// 直接调用 CGAL 点集重载，不需要构造输入三角面。
std::tuple<compas::RowMatrixXd, compas::RowMatrixXi> alpha_wrap_points(
    Eigen::Ref<const compas::RowMatrixXd> v, double alpha, double offset)
{
    check_lengths(alpha, offset);
    const compas::RowMatrixXi no_faces(0, 3);
    auto soup = sindre_repair::read_soup(v, no_faces);
    if (soup.first.empty())
        throw std::invalid_argument("alpha_wrap_points requires at least one point");
    compas::Mesh output;
    {
        nb::gil_scoped_release release;
        CGAL::alpha_wrap_3(soup.first, alpha, offset, output);
        check_wrap(output);
    }
    return export_wrap(output);
}
}

NB_MODULE(_alpha_wrap, m) {
    m.def("alpha_wrap_points", &alpha_wrap_points, "points"_a, "alpha"_a, "offset"_a,
          "将有限点集包裹为封闭三角网格。");
    m.def("alpha_wrap", &alpha_wrap, "vertices"_a, "faces"_a, "alpha"_a, "offset"_a,
          "重建封闭三角网格；alpha 和 offset 使用模型坐标单位。");
}
