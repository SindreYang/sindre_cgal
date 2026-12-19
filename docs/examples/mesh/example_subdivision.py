"""一次 Loop 细分把每个三角面分成四个。"""

import numpy as np

from sindre_cgal.subdivision import mesh_subdivide_loop

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)
sub_vertices, sub_faces = mesh_subdivide_loop((vertices, faces), k=1)
assert len(sub_faces) == 4 * len(faces)
assert len(sub_vertices) == 10  # 四个旧顶点与六个边顶点。
edges = np.sort(sub_faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
_, incidence = np.unique(edges, axis=0, return_counts=True)
np.testing.assert_array_equal(incidence, 2)

print("一次 Loop 细分把每个三角面分成四个：验证通过")
