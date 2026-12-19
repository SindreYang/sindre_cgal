"""在固定尺度下取得四面体点集的外表面。"""

import numpy as np

from sindre_cgal.fixed_alpha_shape import FixedAlphaShape3D

points = np.vstack((np.zeros(3), np.eye(3)))
shape = FixedAlphaShape3D(points, 1.0)
cells, boundary, *_ = shape.get_shape()
assert len(cells) == 1 and len(boundary) == 4
print("实体单元和边界三角面：", len(cells), len(boundary))
