"""对凹多边形区分内部点、边界点和外部点。"""

import numpy as np

from sindre_cgal.polygon_queries import classify_points_in_polygon
from sindre_cgal.polygon_queries import get_polygon_properties

ring = np.array([[0.0, 0], [3, 0], [3, 1], [1, 1], [1, 3], [0, 3]])
info = get_polygon_properties(ring)
assert info.signed_area == 5.0
q = np.array([[0.5, 2], [1, 2], [1.5, 1.5]])
np.testing.assert_array_equal(classify_points_in_polygon(ring, q), [1, 0, -1])

print("对凹多边形区分内部点、边界点和外部点：验证通过")
