"""用二维自然邻居插值重建线性标量场。"""

import numpy as np

from sindre_cgal.interpolation import NaturalNeighborInterpolator2D

sites = np.array([[0.0, 0], [1, 0], [1, 1], [0, 1]])
values = 5 + 2 * sites[:, 0] - 3 * sites[:, 1]
queries = np.array([[0.3, 0.2], [0.4, 0.8], [2, 2]])
interpolator = NaturalNeighborInterpolator2D(sites)
actual = interpolator.interpolate(queries, values)
np.testing.assert_allclose(actual[:2], 5 + 2 * queries[:2, 0] - 3 * queries[:2, 1])
assert np.isnan(actual[-1])  # 凸包以外不做外推。

print("用二维自然邻居插值重建线性标量场：验证通过")
