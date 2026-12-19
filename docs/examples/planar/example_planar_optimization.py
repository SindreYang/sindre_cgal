"""在矩形边界内寻找面积最大的空矩形。"""

import numpy as np

from sindre_cgal.planar_optimization import get_largest_empty_rectangle

points = np.array([[1.0, 1.0]])
box = get_largest_empty_rectangle(points, [[0, 0], [3, 2]])
# 样本点可在边界上，但不能落入空矩形内部。
assert not np.any(np.all((box[0] < points) & (points < box[1]), axis=1))
np.testing.assert_allclose(box, [[1.0, 0], [3.0, 2]])
np.testing.assert_allclose(np.prod(box[1] - box[0]), 4.0)

print("在矩形边界内寻找面积最大的空矩形：验证通过")
