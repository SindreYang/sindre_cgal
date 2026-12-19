// 三角面集合的共享校验与转换，避免隐式丢面。
#pragma once
#include "compas.h"
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace sindre_repair {
using Points = std::vector<compas::Point>;
using Triangles = std::vector<std::vector<std::size_t>>;

// 验证索引和坐标，不经过可能丢弃非法面的 Surface_mesh 转换。
inline std::pair<Points, Triangles> read_soup(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f)
{
    if (v.cols() != 3 || f.cols() != 3 || !v.allFinite() ||
        v.rows() > std::numeric_limits<int>::max() || f.rows() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Expected finite vertices (N,3) and triangles (M,3)");
    Points points;
    Triangles triangles;
    points.reserve(v.rows());
    triangles.reserve(f.rows());
    for (Eigen::Index i = 0; i < v.rows(); ++i)
        points.emplace_back(v(i,0), v(i,1), v(i,2));
    for (Eigen::Index i = 0; i < f.rows(); ++i) {
        std::vector<std::size_t> t(3);
        for (int j = 0; j < 3; ++j) {
            if (f(i,j) < 0 || f(i,j) >= v.rows())
                throw std::invalid_argument("Face index out of bounds");
            t[j] = static_cast<std::size_t>(f(i,j));
        }
        triangles.push_back(t);
    }
    return {std::move(points), std::move(triangles)};
}


} // namespace sindre_repair
