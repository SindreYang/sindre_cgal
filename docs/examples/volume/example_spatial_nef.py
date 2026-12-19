"""用相反闭半空间表示纯平面并定位查询点。"""

import numpy as np

from sindre_cgal.spatial_nef import SpatialNefSet

above = SpatialNefSet.from_halfspace([0, 0, 1, 0])
below = SpatialNefSet.from_halfspace([0, 0, -1, 0])
plane = above & below
points = np.array([[2.0, 1, 0], [2, 1, 1], [2, 1, -1]])
belongs, dimension = plane.locate(points)
np.testing.assert_array_equal(belongs, [True, False, False])
assert dimension[0] == 2  # 不是实体内部，而是二维平面。

print("用相反闭半空间表示纯平面并定位查询点：验证通过")
