"""从两个三角面建立带边界的半边连通关系。"""

import numpy as np

from sindre_cgal.polygon_mesh_connectivity import get_polygon_mesh_connectivity

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
mesh = get_polygon_mesh_connectivity(vertices, [0, 3, 6], [0, 1, 2, 0, 2, 3])
halfedges = mesh.halfedges
assert len(halfedges) == 10
assert np.count_nonzero(halfedges[:, 5] == -1) == 4
# 对偶半边反向连接，同一条边两侧互为对偶。
np.testing.assert_array_equal(halfedges[halfedges[:, 2], :2], halfedges[:, [1, 0]])
np.testing.assert_array_equal(halfedges[halfedges[:, 2], 2], np.arange(len(halfedges)))

print("从两个三角面建立带边界的半边连通关系：验证通过")
