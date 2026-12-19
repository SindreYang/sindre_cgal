"""减小点云密度并保留原始采样位置。"""

import numpy as np

from sindre_cgal.reconstruction import pointset_reduction

x, y = np.meshgrid(np.linspace(0, 1, 10), np.linspace(0, 1, 10))
points = np.column_stack((x.ravel(), y.ravel(), np.zeros(x.size)))
reduced = pointset_reduction(points, spacing=0.3)
assert 0 < len(reduced) < len(points)
assert set(map(tuple, reduced)) <= set(map(tuple, points))
np.testing.assert_array_equal(reduced[:, 2], 0.0)

print("减小点云密度并保留原始采样位置：验证通过")
