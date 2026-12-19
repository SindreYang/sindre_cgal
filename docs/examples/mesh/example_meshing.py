"""用目标边长重采样平面网格。"""

import numpy as np

from sindre_cgal.measure import mesh_area
from sindre_cgal.meshing import trimesh_remesh

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
faces = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
out_vertices, out_faces = trimesh_remesh((vertices, faces), 0.25, 5)
assert len(out_faces) > len(faces)
np.testing.assert_allclose(out_vertices[:, 2], 0.0, atol=1e-12)
np.testing.assert_allclose(mesh_area((out_vertices, out_faces)), 1.0, atol=0.05)

print("用目标边长重采样平面网格：验证通过")
