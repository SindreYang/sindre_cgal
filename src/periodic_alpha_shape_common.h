// 周期 Alpha 的单位格换算、周期单纯形正则表示和行号输出。
#pragma once

#include "periodic_delaunay.h"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <memory>
#include <set>
#include <tuple>

namespace periodic_alpha {
using namespace periodic;

template<int D, std::size_t N>
class PeriodicCollection
{
    using Corner = std::array<int, D + 1>;
    using Simplex = std::array<Corner, N>;
    std::set<Simplex> seen_;
    std::vector<Simplex> rows_;

public:
    template<class Geometry, class GetId>
    void add(const Geometry& geom, GetId&& get_id)
    {
        Simplex row;
        for (std::size_t i = 0; i < N; ++i) {
            row[i][0] = get_id(geom[i].first);
            for (int k = 0; k < D; ++k) row[i][k + 1] = geom[i].second[k];
        }
        // 整体移动到同一个基格；区别同一组站点但不同的真实绕行。
        const Corner base = *std::min_element(row.begin(), row.end());
        for (auto& corner : row)
            for (int k = 0; k < D; ++k) corner[k + 1] -= base[k + 1];
        auto key = row;
        std::sort(key.begin(), key.end());
        if (seen_.insert(key).second) {
            if (rows_.size() >= static_cast<std::size_t>((std::numeric_limits<int>::max)()))
                throw std::overflow_error("Too many periodic alpha simplices");
            rows_.push_back(row);
        }
    }

    std::tuple<Indices, Indices> to_arrays() const
    {
        Indices ids(rows_.size(), N), offsets(rows_.size(), D * N);
        for (std::size_t i = 0; i < rows_.size(); ++i)
            for (std::size_t j = 0; j < N; ++j) {
                ids(i, j) = rows_[i][j][0];
                for (int k = 0; k < D; ++k) offsets(i, D * j + k) = rows_[i][j][k + 1];
            }
        return {std::move(ids), std::move(offsets)};
    }
};

inline Eigen::VectorXi ids_array(const std::set<int>& ids)
{
    Eigen::VectorXi out(ids.size());
    Eigen::Index i = 0;
    for (const int id : ids) out(i++) = id;
    return out;
}

template<bool Weighted>
K::FT alpha_to_unit(double alpha, const K::FT& squared_period)
{
    if (!std::isfinite(alpha) || (!Weighted && alpha < 0))
        throw std::invalid_argument("Expected finite alpha (nonnegative in unweighted mode)");
    return K::FT(alpha) / squared_period;
}

template<class Shape>
Eigen::VectorXd spectrum(const Shape& s, const K::FT& squared_period)
{
    Eigen::VectorXd result(std::distance(s.alpha_begin(), s.alpha_end()));
    Eigen::Index i = 0;
    for (auto alpha = s.alpha_begin(); alpha != s.alpha_end(); ++alpha) {
        const K::FT value = *alpha * squared_period;
        const double x = CGAL::to_double(value);
        if (!std::isfinite(x) || (x == 0 && value != 0))
            throw std::overflow_error("Periodic alpha is outside float64 range");
        result(i++) = x;
    }
    return result;
}
} // namespace periodic_alpha
