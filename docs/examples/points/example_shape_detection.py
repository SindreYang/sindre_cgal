"""从规则点阵中识别平面并验证平面方程。"""

import numpy as np

from sindre_cgal.shape_detection import detect_pointset_planes

x, y = np.meshgrid(np.arange(7.0), np.arange(6.0))
points = np.column_stack((x.ravel(), y.ravel(), np.full(x.size, 2.0)))
normals = np.tile([0.0, 0, 1], (len(points), 1))
labels, planes = detect_pointset_planes(points, normals, max_distance=0.02, neighbors=8, min_region_size=20)
assert len(planes) == 1 and set(labels) == {0}
np.testing.assert_allclose(points @ planes[0, :3] + planes[0, 3], 0.0, atol=1e-10)

print("从规则点阵中识别平面并验证平面方程：验证通过")
