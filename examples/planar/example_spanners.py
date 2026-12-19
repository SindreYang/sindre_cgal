"""构建锥形近邻图并读出边的几何长度。"""

import numpy as np

from sindre_cgal.spanners import get_cone_graph

points = np.array([[0.0, 0], [3, 4], [0, 8]])
edges, lengths = get_cone_graph(points, method="yao", cones=6)
# 在此三点配置中，两条长度为 5 的近邻边必然存在。
distance_by_edge = {tuple(edge): distance for edge, distance in zip(edges, lengths)}
np.testing.assert_allclose([distance_by_edge[(0, 1)], distance_by_edge[(1, 2)]], [5, 5])
np.testing.assert_allclose(lengths, np.linalg.norm(points[edges[:, 0]] - points[edges[:, 1]], axis=1))

print("构建锥形近邻图并读出边的几何长度：验证通过")
