"""剖分四维最远点 Delaunay 并跟踪重复行。"""

import numpy as np

from sindre_cgal.furthest_delaunay_nd import get_furthest_delaunay_triangulation

points = np.vstack((np.zeros(4), np.eye(4), np.zeros(4)))
simplices, representative = get_furthest_delaunay_triangulation(points)
np.testing.assert_array_equal(np.sort(simplices, axis=1), [[0, 1, 2, 3, 4]])
np.testing.assert_array_equal(representative, [0, 1, 2, 3, 4, 0])

print("剖分四维最远点 Delaunay 并跟踪重复行：验证通过")
