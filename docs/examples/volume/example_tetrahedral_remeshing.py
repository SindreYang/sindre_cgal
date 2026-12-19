"""规整体单元方向并保留已标记的四面体体积。"""

import numpy as np

from sindre_cgal.tetrahedral_remeshing import remesh_tetrahedra

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
cells = np.array([[2, 3, 1, 0]], dtype=np.int32)  # 输入的顶点绕序故意反转。
out_v, out_cells, materials = remesh_tetrahedra(vertices, cells, 0.7)
corners = out_v[out_cells]
volume = np.linalg.det(corners[:, 1:] - corners[:, :1]) / 6
assert np.all(volume > 0)
np.testing.assert_allclose(volume.sum(), 1 / 6)
assert set(materials) == {1}
np.testing.assert_array_equal(cells, [[2, 3, 1, 0]])

print("规整体单元方向并保留已标记的四面体体积：验证通过")
