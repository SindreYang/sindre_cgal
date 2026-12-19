// Mesh_3 输入校验与生成核心之间的共享声明。
#pragma once
#include "checked_mesh_query.h"

namespace volume_meshing {
compas::Mesh checked_boundary(mesh_query::VRef V, mesh_query::FRef F);
}
