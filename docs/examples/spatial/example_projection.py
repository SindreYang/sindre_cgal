"""将空间查询点投到目标三角片上。"""

import numpy as np
from compas.datastructures import Mesh

from sindre_cgal.projection import project_points_on_mesh

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
faces = np.array([[0, 1, 2]], dtype=np.int32)
# 此已有入口接收 COMPAS 目标网格；传查询点副本，避免原地写入调用方数组。
target = Mesh.from_vertices_and_faces(vertices.tolist(), faces.tolist())
queries = np.array([[0.25, 0.25, 2.0], [0.2, 0.2, -1.0]])
projected = project_points_on_mesh(queries.copy(), target)
np.testing.assert_allclose(projected, [[0.25, 0.25, 0.0], [0.2, 0.2, 0.0]])
np.testing.assert_allclose(queries[:, 2], [2.0, -1.0])

print("将空间查询点投到目标三角片上：验证通过")
