"""计算四维 Delaunay 单纯形及其边界邻接。"""

import numpy as np

from sindre_cgal.high_dimensional_geometry import get_delaunay_triangulation

points = np.vstack((np.zeros(4), np.eye(4), np.zeros(4)))
simplices, neighbors, facets, representative = get_delaunay_triangulation(points)
assert len(simplices) == 1 and set(simplices[0]) == {0, 1, 2, 3, 4}
assert len(facets) == 5
np.testing.assert_array_equal(neighbors, [[-1] * 5])
np.testing.assert_array_equal(representative, [0, 1, 2, 3, 4, 0])

print("计算四维 Delaunay 单纯形及其边界邻接：验证通过")
