"""取出单位周期域中 Alpha 形状的跨边界三角形。"""

import numpy as np

from sindre_cgal.periodic_alpha_shape import PeriodicAlphaShape2D

points = np.random.default_rng(7).uniform(0.01, 0.99, (20, 2))
result = PeriodicAlphaShape2D(points).get_shape(2)
indices, offsets = result.faces
triangles = points[indices] + offsets
area = 0.5 * np.abs(np.linalg.det(triangles[:, 1:] - triangles[:, :1])).sum()
np.testing.assert_allclose(area, 1.0)
print("三角形覆盖的面积：", area)
