"""判别相切圆的交点及其二重性。"""

import numpy as np

from sindre_cgal.circular_intersections import intersect_circles

# 圆参数为 cx、cy、半径。
points, multiplicity, coincident = intersect_circles([0, 0, 1], [2, 0, 1])
np.testing.assert_allclose(points, [[1.0, 0.0]])
np.testing.assert_array_equal(multiplicity, [2])
assert not coincident

print("判别相切圆的交点及其二重性：验证通过")
