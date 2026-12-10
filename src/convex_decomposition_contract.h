// 精确凸分解的数组输入、产物与后检查边界。
#pragma once
#include "compas.h"
#include <utility>
#include <vector>

namespace convex_decomposition {
using V = compas::RowMatrixXd;
using F = compas::RowMatrixXi;
using VRef = Eigen::Ref<const V>;
using FRef = Eigen::Ref<const F>;
using Piece = std::pair<V, F>;
void check_input(VRef points, FRef faces);
void check_output(VRef points, FRef faces, const std::vector<Piece>& pieces);
std::vector<Piece> run(VRef points, FRef faces);
}
