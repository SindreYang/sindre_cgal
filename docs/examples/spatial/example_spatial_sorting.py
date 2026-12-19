"""按希尔伯特顺序排列点以改善邻域相近性。"""

import numpy as np

from sindre_cgal.spatial_sorting import get_spatial_sort_order

points = np.random.default_rng(6).uniform(-1, 1, size=(512, 2))
order = get_spatial_sort_order(points, method="hilbert")
np.testing.assert_array_equal(np.sort(order), np.arange(len(points)))
before = np.linalg.norm(np.diff(points, axis=0), axis=1).mean()
after = np.linalg.norm(np.diff(points[order], axis=0), axis=1).mean()
assert after < before / 2

print("按希尔伯特顺序排列点以改善邻域相近性：验证通过")
