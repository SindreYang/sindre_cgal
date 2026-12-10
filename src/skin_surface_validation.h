// Skin Surface 输出转换之后的可用性与连通域验证。
#pragma once
#include "compas.h"

namespace skin_surface_output {
Eigen::VectorXi validate(const compas::RowMatrixXd& vertices, compas::RowMatrixXi& faces);
}
