"""保留两个闭区域相切时的公共边。"""

import numpy as np

from sindre_cgal.planar_nef import PlanarNefSet

left = PlanarNefSet.from_polygon([[0, 0], [1, 0], [1, 1], [0, 1]])
right = PlanarNefSet.from_polygon([[1, 0], [2, 0], [2, 1], [1, 1]])
edge = left & right
query = np.array([[1.0, 0.5], [1.0, 1], [0.9, 0.9], [2, 2]])
np.testing.assert_array_equal(edge.contains(query), [True, True, False, False])
assert not edge.interior().contains(query).any()  # 公共边没有二维内部。

print("保留两个闭区域相切时的公共边：验证通过")
