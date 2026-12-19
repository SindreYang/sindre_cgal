"""从规则标量网格提取指定 X 位置的等值面。"""

import numpy as np

from sindre_cgal.isosurfacing import get_grid_isosurface

values = np.indices((6, 7, 9), dtype=float)[0] - 2.25
vertices, faces = get_grid_isosurface(values, method="marching_cubes")
assert len(faces) > 0
np.testing.assert_allclose(vertices[:, 0], 2.25)
edges = np.sort(faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
_, incidence = np.unique(edges, axis=0, return_counts=True)
assert np.any(incidence == 1)  # 取决于输入网格范围，算法不会自动封边。

print("从规则标量网格提取指定 X 位置的等值面：验证通过")
