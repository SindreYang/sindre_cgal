"""用二维最优传输从直线点列重建两端连接。"""

import numpy as np

from sindre_cgal.transport_reconstruction import reconstruct_pointset_2d

points = np.column_stack((np.linspace(-1.0, 1.0, 31), np.zeros(31)))
vertices, edges, isolated, sources, stats = reconstruct_pointset_2d(points, target_vertices=2)
np.testing.assert_allclose(vertices, points[[0, -1]])
np.testing.assert_array_equal(edges, [[0, 1]])
np.testing.assert_array_equal(sources, [0, 30])
assert len(isolated) == 0 and stats["stop_reason"] == "target_reached"

print("用二维最优传输从直线点列重建两端连接：验证通过")
