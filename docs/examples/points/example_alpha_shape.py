"""取得二维 Alpha 形状并保留孤立顶点的原下标。"""

import numpy as np

from sindre_cgal.alpha_shape import AlphaShape2D

points = np.array([[0.0, 0], [2, 0], [0, 2], [10, 11]])
triangles, boundary, singular, isolated = AlphaShape2D(points).get_shape(2.0, regularized=False)
np.testing.assert_array_equal(np.sort(triangles, axis=1), [[0, 1, 2]])
np.testing.assert_array_equal(boundary, [[0, 1], [0, 2], [1, 2]])
assert len(singular) == 0
np.testing.assert_array_equal(isolated, [3])

print("取得二维 Alpha 形状并保留孤立顶点的原下标：验证通过")
