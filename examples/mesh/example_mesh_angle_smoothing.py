"""固定网格边界并改善狭长三角形。"""

import numpy as np

from sindre_cgal.mesh_angle_smoothing import smooth_mesh_angles

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.91, 0.07, 0]])
faces = np.array([[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]], dtype=np.int32)
smoothed, triangles = smooth_mesh_angles((vertices, faces), iterations=20)
np.testing.assert_array_equal(triangles, faces)
np.testing.assert_array_equal(smoothed[:4], vertices[:4])

# 计算中心点到正方形四边的最小间距；偏斜缓解后该间距增加。
margin = np.min(np.r_[smoothed[-1, :2], 1 - smoothed[-1, :2]])
assert margin > 0.1

print("固定网格边界并改善狭长三角形：验证通过")
