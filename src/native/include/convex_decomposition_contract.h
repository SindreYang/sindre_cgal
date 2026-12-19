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
void orient_approximate_output(VRef points, F& faces);
void check_output(VRef points, FRef faces, const std::vector<Piece>& pieces);
std::vector<Piece> run(VRef points, FRef faces);
std::vector<Piece> approximate(VRef points,FRef faces,int max_parts,int depth,bool refit,
                               int voxels,double error,bool split_concavity);
}
