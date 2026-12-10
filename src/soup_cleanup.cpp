// CGAL 三角面集合显式清理，不将输入转换成半边网格。
#include "repair_soup.h"
#include <CGAL/Polygon_mesh_processing/repair_polygon_soup.h>
#include <CGAL/Polygon_mesh_processing/orient_polygon_soup.h>
#include <array>

namespace {
namespace PMP = CGAL::Polygon_mesh_processing;

// 保留三角面数据形式；输出顶点、面及其索引允许重排。
std::tuple<compas::RowMatrixXd, compas::RowMatrixXi> clean_triangle_soup(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    Eigen::Ref<const compas::RowMatrixXi> faces,
    bool require_same_orientation)
{
    auto [points, input] = sindre_repair::read_soup(vertices, faces);
    std::vector<std::array<std::size_t, 3>> triangles;
    triangles.reserve(input.size());
    {
        nb::gil_scoped_release release;
        // 固定长度三角面：额外用 CGAL 精确谓词删除三点共线面。
        for (const auto& row : input)
            if (!CGAL::collinear(points[row[0]], points[row[1]], points[row[2]]))
                triangles.push_back({row[0], row[1], row[2]});
        if (triangles.empty())
            points.clear();
        else
            PMP::repair_polygon_soup(points, triangles,
                CGAL::parameters::require_same_orientation(require_same_orientation));
    }
    compas::RowMatrixXd xyz(points.size(), 3);
    compas::RowMatrixXi ids(triangles.size(), 3);
    for (std::size_t i = 0; i < points.size(); ++i)
        xyz.row(i) << CGAL::to_double(points[i].x()), CGAL::to_double(points[i].y()), CGAL::to_double(points[i].z());
    for (std::size_t i = 0; i < triangles.size(); ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            if (triangles[i][j] >= points.size())
                throw std::runtime_error("CGAL returned an invalid triangle index");
            ids(i, j) = static_cast<int>(triangles[i][j]);
        }
    return {std::move(xyz), std::move(ids)};
}
// 只允许改变各面的绕序；如果 CGAL 必须复制顶点，拒绝其结果。
compas::RowMatrixXi orient_triangle_soup(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    Eigen::Ref<const compas::RowMatrixXi> faces)
{
    auto [points, triangles] = sindre_repair::read_soup(vertices, faces);
    if (triangles.empty())
        return compas::RowMatrixXi(0, 3);
    {
        nb::gil_scoped_release release;
        for (const auto& row : triangles)
            if (CGAL::collinear(points[row[0]], points[row[1]], points[row[2]]))
                throw std::invalid_argument("orientation does not accept degenerate triangles");
        if (!PMP::orient_polygon_soup(points, triangles) ||
            points.size() != static_cast<std::size_t>(vertices.rows()) ||
            triangles.size() != static_cast<std::size_t>(faces.rows()))
            throw std::runtime_error("orientation would change triangle soup topology");
    }
    compas::RowMatrixXi result(faces.rows(), 3);
    for (Eigen::Index i = 0; i < faces.rows(); ++i)
        for (Eigen::Index j = 0; j < 3; ++j)
            result(i, j) = static_cast<int>(triangles[i][j]);
    return result;
}

}

NB_MODULE(_soup_cleanup, m) {
    m.def("orient_triangle_soup", &orient_triangle_soup, "vertices"_a, "faces"_a,
        "统一共享边绕序；需要复制顶点时拒绝输出。");
    m.def("clean_triangle_soup", &clean_triangle_soup, "vertices"_a, "faces"_a,
        "require_same_orientation"_a = true,
        "返回清理后的新三角面集合；不修改输入数组。");
}
