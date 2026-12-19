"""用固定种子在球面上生成可重复的点。"""

import numpy as np

from sindre_cgal.point_generators import get_random_points

points = get_random_points(32, dimension=3, domain="sphere", size=2.0, seed=23)
np.testing.assert_allclose(np.linalg.norm(points, axis=1), 2.0)
print("球面点数：", len(points))
