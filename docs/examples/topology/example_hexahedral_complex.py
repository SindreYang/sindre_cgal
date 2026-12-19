"""找出邻接六面体的公共面和边界面。"""

import numpy as np

from sindre_cgal.hexahedral_complex import get_hexahedral_incidence

local = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
# 连续坐标需要复用同一顶点索引，才能把两个单元的接触面识别为共享面。
lookup = {}
cells = [[lookup.setdefault(tuple(p), len(lookup)) for p in local + [x, 0, 0]] for x in range(2)]
vertices = np.asarray(list(lookup))
faces, _, _, owners, border = get_hexahedral_incidence(vertices, cells)
assert len(faces) == 11 and len(border) == 10
inside = np.flatnonzero(owners[:, 1] >= 0)
np.testing.assert_array_equal(owners[inside], [[0, 1]])
np.testing.assert_allclose(vertices[faces[inside[0]], 0], 1.0)

print("找出邻接六面体的公共面和边界面：验证通过")
