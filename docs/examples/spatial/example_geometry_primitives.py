"""计算三维采样点的最小包围球。"""

import numpy as np

from sindre_cgal.geometry_primitives import get_min_enclosing_ball

points = np.array([[0.0, 0, 0], [4, 0, 0], [2, 0.5, 0], [2, 0, 1]])
center, radius = get_min_enclosing_ball(points)
np.testing.assert_allclose(center, [2.0, 0, 0], atol=1e-12)
np.testing.assert_allclose(radius, 2.0)
assert (np.linalg.norm(points - center, axis=1) <= radius + 1e-12).all()

print("计算三维采样点的最小包围球：验证通过")
