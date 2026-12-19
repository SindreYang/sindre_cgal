"""求两个相交球面的交圆。"""

import numpy as np

from sindre_cgal.spherical_intersections import intersect_spheres

points, circles, coincident = intersect_spheres([0, 0, 0, 2], [2, 0, 0, 2])
assert not coincident and len(points) == 0 and len(circles) == 1
# 每个交圆依次返回三维圆心、半径和三维法向。
np.testing.assert_allclose(circles[0], [1, 0, 0, np.sqrt(3), 1, 0, 0])

print("求两个相交球面的交圆：验证通过")
