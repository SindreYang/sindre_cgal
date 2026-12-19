"""计算周期正则剖分并验证一个周期的覆盖体积。"""

import numpy as np

from sindre_cgal.periodic_regular import get_periodic_regular_triangulation

points = np.array([[0.1, 0.1, 0.1], [0.9, 0.1, 0.1], [0.1, 0.91, 0.1], [0.1, 0.1, 0.89], [0.101, 0.101, 0.101]])
weights = np.array([0.01, 0.01, 0.01, 0.01, 0.001])
cells, shift, representatives, hidden = get_periodic_regular_triangulation(points, weights)
physical = points[cells] + shift  # 周期默认为 1，要叠加整数平移。
volumes = np.linalg.det(physical[:, 1:] - physical[:, :1]) / 6
assert np.all(volumes > 0)
np.testing.assert_allclose(volumes.sum(), 1.0)
assert hidden[-1] and 4 not in cells
np.testing.assert_array_equal(representatives, np.arange(len(points)))

print("计算周期正则剖分并验证一个周期的覆盖体积：验证通过")
