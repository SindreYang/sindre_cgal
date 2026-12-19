"""从三个站点构建 Voronoi 图并查询等距邻居。"""

import numpy as np

from sindre_cgal.voronoi_2 import VoronoiDiagram2

diagram = VoronoiDiagram2(np.array([[0.0, 0], [2, 0], [0, 2]]))
geometry = diagram.get_geometry()
np.testing.assert_allclose(geometry.vertices, [[1.0, 1.0]])
assert len(geometry.rays) == 3
dimensions, offsets, neighbors = diagram.locate([[1.0, 1.0]])
np.testing.assert_array_equal(dimensions, [0])
np.testing.assert_array_equal(neighbors[offsets[0] : offsets[1]], [0, 1, 2])

print("从三个站点构建 Voronoi 图并查询等距邻居：验证通过")
