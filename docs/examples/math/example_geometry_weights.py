"""求直角三角形的重心面积权重。"""

import numpy as np

from sindre_cgal.geometry_weights import get_triangle_region_areas

# 每个顶点的重心面积为三角形总面积的三分之一，下面的三角形面积为 2。
triangles = np.array([[[2.0, 0], [0.0, 0], [0.0, 2]], [[4.0, 0], [0.0, 0], [0.0, 4]]])
weights = get_triangle_region_areas(triangles, method="barycentric")
np.testing.assert_allclose(weights, [2 / 3, 8 / 3])

print("求直角三角形的重心面积权重：验证通过")
