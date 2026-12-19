"""用 AABB 树查询最近面和平方距离。"""

import numpy as np

from sindre_cgal.spatial import TriangleAABBTree

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 2], [1, 0, 2], [0, 1, 2]])
faces = np.array([[3, 4, 5], [0, 1, 2]], dtype=np.int32)
tree = TriangleAABBTree(vertices, faces)
closest, face_ids, squared_distance = tree.get_closest_points([[0.25, 0.25, -1.0], [0.25, 0.25, 2.5]])
np.testing.assert_allclose(closest, [[0.25, 0.25, 0.0], [0.25, 0.25, 2.0]])
np.testing.assert_array_equal(face_ids, [1, 0])
np.testing.assert_allclose(squared_distance, [1.0, 0.25])

print("用 AABB 树查询最近面和平方距离：验证通过")
