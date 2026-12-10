// CGAL 三角面集合自相交检测及精确切分。
#include "repair_soup.h"
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/autorefinement.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>

namespace PMP = CGAL::Polygon_mesh_processing;
namespace {
using sindre_repair::read_soup;

// 返回原始输入面索引；退化面按 CGAL 约定报告为 (i,i)。
compas::RowMatrixXi get_pairs(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f)
{
    auto [points, triangles] = read_soup(v,f);
    std::vector<std::pair<std::size_t,std::size_t>> pairs;
    if (!triangles.empty())
        PMP::triangle_soup_self_intersections(points, triangles, std::back_inserter(pairs));
    for (auto& p : pairs)
        if (p.first > p.second) std::swap(p.first,p.second);
    std::sort(pairs.begin(),pairs.end());
    pairs.erase(std::unique(pairs.begin(),pairs.end()),pairs.end());
    compas::RowMatrixXi result(pairs.size(),2);
    for (std::size_t i=0;i<pairs.size();++i) {
        result(i,0)=static_cast<int>(pairs[i].first);
        result(i,1)=static_cast<int>(pairs[i].second);
    }
    return result;
}

// 仅检测，避免分配全部相交对。
bool has_pairs(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f)
{
    auto [points,triangles]=read_soup(v,f);
    return !triangles.empty() && PMP::does_triangle_soup_self_intersect(points,triangles);
}

// 精确切分并迭代舍入；失败时拒绝输出，不保证流形或水密。
std::tuple<compas::RowMatrixXd,compas::RowMatrixXi> refine(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f,
    unsigned int iterations, unsigned int grid_size)
{
    if (iterations == 0 || grid_size == 0 || grid_size >= 52)
        throw std::invalid_argument("iterations must be positive; grid_size must be 1..51");
    auto [points,triangles]=read_soup(v,f);
    if (triangles.empty())
        return {compas::RowMatrixXd(v),compas::RowMatrixXi(f)};
    // CGAL 6.2.1 内部用 int 常量调用 std::min；上面已校验转换范围。
    const bool success=PMP::autorefine_triangle_soup(
        points,triangles,CGAL::parameters::apply_iterative_snap_rounding(true)
        .number_of_iterations(iterations).snap_grid_size(static_cast<int>(grid_size)));
    if (!success || triangles.empty() || PMP::does_triangle_soup_self_intersect(points,triangles))
        throw std::runtime_error("CGAL autorefinement did not produce a nonempty intersection-free soup");
    if (points.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        triangles.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("Output exceeds int32 mesh indexing");
    compas::RowMatrixXd out_v(points.size(),3);
    compas::RowMatrixXi out_f(triangles.size(),3);
    for (std::size_t i=0;i<points.size();++i) {
        out_v(i,0)=CGAL::to_double(points[i].x());
        out_v(i,1)=CGAL::to_double(points[i].y());
        out_v(i,2)=CGAL::to_double(points[i].z());
    }
    if (!out_v.allFinite()) throw std::runtime_error("Nonfinite output");
    for (std::size_t i=0;i<triangles.size();++i)
        for (int j=0;j<3;++j) {
            if (triangles[i][j] >= points.size())
                throw std::runtime_error("CGAL returned an invalid face index");
            out_f(i,j)=static_cast<int>(triangles[i][j]);
        }
    return {std::move(out_v),std::move(out_f)};
}
}

NB_MODULE(_repair,m) {
    m.def("get_self_intersections",&get_pairs,"vertices"_a,"faces"_a,
          "返回自相交面索引对，退化面为 (i,i)。");
    m.def("has_self_intersections",&has_pairs,"vertices"_a,"faces"_a,
          "检测三角面集合的自相交。");
    m.def("autorefine",&refine,"vertices"_a,"faces"_a,
          "iterations"_a=5,"grid_size"_a=23,
          "精确切分和迭代舍入；失败抛出异常。");
}
