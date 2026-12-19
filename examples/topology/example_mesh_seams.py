"""在正方形三角网格中沿指定对角线切开缝。"""

import numpy as np

from sindre_cgal.mesh_seams import cut_mesh_seams

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
faces = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
cut = np.array([[0, 2]], dtype=np.int32)
out_v, out_f, vertex_sources, sides = cut_mesh_seams((vertices, faces), cut)
assert len(out_v) == 6 and set(out_f[0]).isdisjoint(out_f[1])
np.testing.assert_array_equal(vertex_sources[out_f], faces)
np.testing.assert_array_equal(vertex_sources[sides[0]], [[0, 2], [0, 2]])

print("在正方形三角网格中沿指定对角线切开缝：验证通过")
