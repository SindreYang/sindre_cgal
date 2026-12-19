"""求两个凸球面多边形的八边形交集。"""

import numpy as np

from sindre_cgal.convex_spherical_intersection import intersect_convex_spherical_polygons

# 用射线和 z=1 的交点表示同一半球的顶点方向，不需先归一化。
a = np.array([[-2.0, -2, 1], [2, -2, 1], [2, 2, 1], [-2, 2, 1]])
b = np.array([[0.0, -3, 1], [3, 0, 1], [0, 3, 1], [-3, 0, 1]])
result = intersect_convex_spherical_polygons(a, b)
directions = result.unit_directions
np.testing.assert_allclose(np.linalg.norm(directions, axis=1), 1.0)
projected = np.abs(directions[:, :2] / directions[:, 2, None])
assert len(projected) == 8
np.testing.assert_allclose(np.sort(projected, axis=1), np.tile([1, 2], (8, 1)))

print("求两个凸球面多边形的八边形交集：验证通过")
