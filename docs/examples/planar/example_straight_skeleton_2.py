"""用直骨架计算正方形向内偏移的轮廓。"""

import numpy as np

from sindre_cgal.straight_skeleton_2 import offset_polygon

square = np.array([[0.0, 0, 0], [4, 0, 0], [4, 4, 0], [0, 4, 0]])
rings = offset_polygon(square, 1.0)
assert len(rings) == 1
xy = np.asarray(rings[0])[:, :2]
np.testing.assert_allclose(xy.min(axis=0), [1.0, 1.0])
np.testing.assert_allclose(xy.max(axis=0), [3.0, 3.0])
assert {tuple(p) for p in xy} == {(1.0, 1.0), (1.0, 3.0), (3.0, 1.0), (3.0, 3.0)}

print("用直骨架计算正方形向内偏移的轮廓：验证通过")
