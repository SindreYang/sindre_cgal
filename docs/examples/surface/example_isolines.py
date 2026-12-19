"""从已有顶点标量提取半高等值线。"""

import numpy as np
from compas.datastructures import Mesh

from sindre_cgal.geodesics import exact_geodesic_distances
from sindre_cgal.isolines import isolines

# 此接口沿用已存在的 COMPAS Mesh 适配；几何和标量仍来自数值数组。
vertices = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
faces = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
mesh = Mesh.from_vertices_and_faces(vertices.tolist(), faces.tolist())
# 从底边的两个顶点计算距离。1.0.1 中先加载 geodesics，也会注册共享的原生向量类型。
distances = exact_geodesic_distances((vertices, faces), [0, 1])
np.testing.assert_allclose(distances, [0.0, 0.0, 1.0, 1.0])
lines = isolines(mesh, distances, isovalues=[0.5], resample=False)
assert len(lines) == 1
line = lines[0]
np.testing.assert_allclose(line[:, 1], 0.5)
np.testing.assert_allclose([line[:, 0].min(), line[:, 0].max()], [0.0, 1.0])

print("从已有顶点标量提取半高等值线：验证通过")
