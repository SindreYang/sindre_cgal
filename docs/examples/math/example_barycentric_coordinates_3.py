"""用四面体重心权重还原三维点。"""

import numpy as np

from sindre_cgal.barycentric_coordinates_3 import get_tetrahedron_barycentric_coordinates

tetrahedron = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
query = np.array([[0.25, 0.25, 0.25], [2.0, -1, 0.5]])
weights = get_tetrahedron_barycentric_coordinates(tetrahedron, query)
np.testing.assert_allclose(weights[0], [0.25, 0.25, 0.25, 0.25])
assert weights[1].min() < 0.0  # 外部点仍可由带符号的坐标表示。
np.testing.assert_allclose(weights @ tetrahedron, query)

print("用四面体重心权重还原三维点：验证通过")
