"""在庞加莱圆盘中建立双曲 Delaunay 三角剖分。"""

import numpy as np

from sindre_cgal.hyperbolic_triangulation import get_hyperbolic_delaunay

points = np.array([[0.0, 0], [0.25, 0], [0, 0.25], [0, 0]])
faces, edges, representative = get_hyperbolic_delaunay(points)
np.testing.assert_array_equal(faces, [[0, 1, 2]])
np.testing.assert_array_equal(edges, [[0, 1], [0, 2], [1, 2]])
np.testing.assert_array_equal(representative, [0, 1, 2, 0])

print("在庞加莱圆盘中建立双曲 Delaunay 三角剖分：验证通过")
