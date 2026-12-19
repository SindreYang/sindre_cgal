"""简化平面网格并保留总面积。"""

import numpy as np

from sindre_cgal.measure import mesh_area
from sindre_cgal.simplification import simplify_mesh

n = 7
vertices = np.array([(x, y, 0.0) for y in range(n) for x in range(n)])
faces = []
for y in range(n - 1):
    for x in range(n - 1):
        i = y * n + x
        faces.extend(([i, i + 1, i + n + 1], [i, i + n + 1, i + n]))
faces = np.asarray(faces, dtype=np.int32)
out_vertices, out_faces = simplify_mesh((vertices, faces), 0.62)
assert 0 < len(out_faces) < len(faces)
np.testing.assert_allclose(mesh_area((out_vertices, out_faces)), (n - 1) ** 2)

print("简化平面网格并保留总面积：验证通过")
