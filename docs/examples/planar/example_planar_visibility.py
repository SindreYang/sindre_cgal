"""求矩形中从观察点可见的区域。"""

import numpy as np

from sindre_cgal.planar_visibility import PlanarVisibilitySession

polygon = [[0, 0], [4, 0], [4, 3], [0, 3]]
session = PlanarVisibilitySession([polygon], method="simple_polygon")
ring, needles = session.query([1, 1])
x, y = ring.T
area = abs(x @ np.roll(y, 1) - y @ np.roll(x, 1)) / 2
np.testing.assert_allclose(area, 12.0)
print("可见面积：", area)
