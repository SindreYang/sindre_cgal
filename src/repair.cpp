// CGAL 三角面集合自相交检测及精确切分。
#include "compas.h"
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/autorefinement.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>

namespace PMP = CGAL::Polygon_mesh_processing;
namespace {
using Points = std::vector<compas::Point>;
using Triangles = std::vector<std::array<std::size_t, 3>>;

// 验证索引和坐标，不经过可能丢弃非法面的 Surface_mesh 转换。
std::pair<Points, Triangles> read_soup(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f)
{
    if (v.cols() != 3 || f.cols() != 3 || !v.allFinite())
        throw std::invalid_argument("Expected finite vertices (N,3) and triangles (M,3)");
    Points points;
    Triangles triangles;
    points.reserve(v.rows());
    triangles.reserve(f.rows());
    for (Eigen::Index i = 0; i < v.rows(); ++i)
        points.emplace_back(v(i,0), v(i,1), v(i,2));
    for (Eigen::Index i = 0; i < f.rows(); ++i) {
        std::array<std::size_t,3> t{};
        for (int j = 0; j < 3; ++j) {
            if (f(i,j) < 0 || f(i,j) >= v.rows())
                throw std::invalid_argument("Face index out of bounds");
            t[j] = static_cast<std::size_t>(f(i,j));
        }
        triangles.push_back(t);
    }
    return {std::move(points), std::move(triangles)};
}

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
    const bool success=PMP::autorefine_triangle_soup(
        points,triangles,CGAL::parameters::apply_iterative_snap_rounding(true)
        .number_of_iterations(iterations).snap_grid_size(grid_size));
    if (!success || triangles.empty() || PMP::does_triangle_soup_self_intersect(points,triangles))
        throw std::runtime_error("CGAL autorefinement did not produce a nonempty intersection-free soup");
    if (points.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("Output exceeds int32 vertex indexing");
    compas::RowMatrixXd out_v(points.size(),3);
    compas::RowMatrixXi out_f(triangles.size(),3);
    for (std::size_t i=0;i<points.size();++i) {
        out_v(i,0)=CGAL::to_double(points[i].x());
        out_v(i,1)=CGAL::to_double(points[i].y());
        out_v(i,2)=CGAL::to_double(points[i].z());
    }
    if (!out_v.allFinite()) throw std::runtime_error("Nonfinite output");
    for (std::size_t i=0;i<triangles.size();++i)
        for (int j=0;j<3;++j) out_f(i,j)=static_cast<int>(triangles[i][j]);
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
