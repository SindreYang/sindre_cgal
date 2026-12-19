"""沿公共对角线合并两个共面三角形。"""

import numpy as np

from sindre_cgal.halfedge_face_join import join_coplanar_faces

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
offsets = [0, 3, 6]
corners = [0, 1, 2, 0, 2, 3]
merged = join_coplanar_faces(vertices, offsets, corners, [0, 2])
np.testing.assert_array_equal(merged.face_offsets, [0, 4])
np.testing.assert_array_equal(merged.face_vertices, [0, 1, 2, 3])
np.testing.assert_array_equal(merged.merged_from, [0, 1])

print("沿公共对角线合并两个共面三角形：验证通过")
