"""按闭合三角范围找回原始点索引。"""

import numpy as np

from sindre_cgal.planar_point_set import PlanarPointSet

points = np.array([[0.0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5], [0.5, 0], [0.5, 0]])
index = PlanarPointSet(points)
hits = index.get_points_in_triangle([[0, 0], [0, 1], [1, 0]])
# 三角形边界上的点和同坐标的输入行都不丢失。
np.testing.assert_array_equal(hits, [0, 1, 3, 4, 5, 6])

print("按闭合三角范围找回原始点索引：验证通过")
