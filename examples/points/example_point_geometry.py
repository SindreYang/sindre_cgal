"""计算二维凸包并映射回输入点。"""

import numpy as np

from sindre_cgal.point_geometry import convex_hull_indices

points = np.array([[0.2, 0.2], [1, 1], [0, 1], [0, 0], [1, 0]])
hull = convex_hull_indices(points)
assert set(hull) == {1, 2, 3, 4}
x, y = points[hull].T
np.testing.assert_allclose((x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2, 1.0)

print("计算二维凸包并映射回输入点：验证通过")
