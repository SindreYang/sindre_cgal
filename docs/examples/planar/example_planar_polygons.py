"""对两个重叠平面区域求交集面积。"""

import numpy as np

from sindre_cgal.planar_polygons import polygon_boolean

a = np.array([[0.0, 0], [2, 0], [2, 2], [0, 2]])
b = a + [1, 0]
# 每个区域按 [外环, 孔1, …] 传入；这是两个没有孔的区域。
regions = polygon_boolean([[a]], [[b]], operation="intersection")
assert len(regions) == 1 and len(regions[0]) == 1
x, y = regions[0][0].T
area = abs(x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2
np.testing.assert_allclose(area, 2.0)

print("对两个重叠平面区域求交集面积：验证通过")
