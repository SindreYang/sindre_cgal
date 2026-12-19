"""识别并补回四面体缺失的底面。"""

import numpy as np

from sindre_cgal.mesh_hole_filling import fill_mesh_hole
from sindre_cgal.mesh_hole_filling import get_mesh_boundary_loops

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)
open_mesh = (vertices, faces[1:])
rings = get_mesh_boundary_loops(open_mesh)
assert len(rings) == 1 and set(rings[0]) == {0, 1, 2}
filled = fill_mesh_hole(open_mesh, rings[0])
assert len(filled.patch_face_indices) == 1
assert set(filled.faces[filled.patch_face_indices][0]) == {0, 1, 2}
assert not get_mesh_boundary_loops((filled.vertices, filled.faces))

print("识别并补回四面体缺失的底面：验证通过")
