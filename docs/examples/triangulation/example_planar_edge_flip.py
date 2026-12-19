"""翻转正方形三角剖分的内部对角线。"""

import numpy as np

from sindre_cgal.planar_edge_flip import flip_planar_triangulation_edge

points = np.array([[0.0, 0], [1, 0], [1, 1], [0, 1]])
triangles = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
result = flip_planar_triangulation_edge(points, triangles, [0, 2])
np.testing.assert_array_equal(result.replacement_edge, [1, 3])
np.testing.assert_array_equal(result.affected_face_indices, [0, 1])
assert {tuple(sorted(f)) for f in result.faces} == {(0, 1, 3), (1, 2, 3)}

print("翻转正方形三角剖分的内部对角线：验证通过")
