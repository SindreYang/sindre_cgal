"""把查询点投影到二维半空间交集。"""

import numpy as np

from sindre_cgal.halfspace_projection import project_points_to_halfspaces

points = np.array([[2.0, 0], [-2, -2], [0, 3], [1, 1]])
# 两个不等式分别是 x+y≤0 和 x-y≤0。
normals = np.array([[1.0, 1], [1, -1]])
projected, distances, offsets, active = project_points_to_halfspaces(points, normals, [0, 0])
np.testing.assert_allclose(projected, [[0, 0], [-2, -2], [-1.5, 1.5], [0, 0]])
np.testing.assert_allclose(distances, np.linalg.norm(points - projected, axis=1))
np.testing.assert_array_equal(active[offsets[0] : offsets[1]], [0, 1])

print("把查询点投影到二维半空间交集：验证通过")
