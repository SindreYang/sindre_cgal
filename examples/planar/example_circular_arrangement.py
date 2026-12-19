"""用两段半圆弧构成闭合平面布置。"""

import numpy as np

from sindre_cgal.circular_arrangement import CircularArrangement2

# 每段圆弧依次给起点、弧上点、终点。
arcs = np.array([[[-1.0, 0], [0, 1], [1, 0]], [[1.0, 0], [0, -1], [-1, 0]]])
arrangement = CircularArrangement2(arcs=arcs)
geometry = arrangement.get_geometry()
assert geometry.face_count == 2
np.testing.assert_allclose(geometry.edge_circles, [[0, 0, 1], [0, 0, 1]])
locations, _, _ = arrangement.locate([[0.0, 0], [2.0, 0]])
assert locations[0, 1] != locations[1, 1]  # 圆内与圆外属于不同面。

print("用两段半圆弧构成闭合平面布置：验证通过")
