"""估计最近邻点间距并和直接计算对照。"""

import numpy as np

from sindre_cgal.pointset_scales import get_average_point_spacing

points = np.random.default_rng(880).random((32, 3))
k = 5
spacing = get_average_point_spacing(points, k)
# CGAL 的这个统计量包含每个样本自身的零距离。
distance = np.linalg.norm(points[:, None] - points[None], axis=-1)
reference = np.sort(distance, axis=-1)[:, : k + 1].mean()
np.testing.assert_allclose(spacing, reference)

print("估计最近邻点间距并和直接计算对照：验证通过")
