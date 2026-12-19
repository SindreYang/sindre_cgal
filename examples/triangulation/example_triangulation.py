"""在 XY 平面上把正方形和中心点剖分成四个三角形。"""

import numpy as np

from sindre_cgal.triangulation import delaunay_triangulation

points = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.5, 0]])
faces = delaunay_triangulation(points)
assert {tuple(sorted(f)) for f in faces} == {(0, 1, 4), (1, 2, 4), (2, 3, 4), (0, 3, 4)}
a, b, c = points[faces].transpose(1, 0, 2)
np.testing.assert_allclose(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2, 1.0)

print("在 XY 平面上把正方形和中心点剖分成四个三角形：验证通过")
