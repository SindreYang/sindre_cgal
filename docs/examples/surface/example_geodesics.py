"""求平面网格上的精确测地距离。"""

import numpy as np

from sindre_cgal.geodesics import exact_geodesic_distances

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
faces = np.array([[0, 1, 3], [1, 2, 3]], dtype=np.int32)
# 0→2 的最短路径穿过三角形内部，而不是沿网格边走。
distances = exact_geodesic_distances((vertices, faces), [0])
np.testing.assert_allclose(distances, [0, 1, np.sqrt(2), 1])

print("求平面网格上的精确测地距离：验证通过")
