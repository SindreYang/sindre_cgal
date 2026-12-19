"""提取两个三角面的交线。"""

import numpy as np

from sindre_cgal.intersections import intersection_mesh_mesh

a = np.array([[0.0, 0, 0], [2, 0, 0], [0, 2, 0]])
b = np.array([[0.5, 0.25, -1.0], [0.5, 0.25, 1], [0.5, 1, 0]])
faces = np.array([[0, 1, 2]], dtype=np.int32)
lines = intersection_mesh_mesh((a, faces), (b, faces))
assert len(lines) == 1
points = np.asarray(lines[0])
np.testing.assert_allclose(points[:, 0], 0.5)
np.testing.assert_allclose(points[:, 2], 0.0)
np.testing.assert_allclose(np.sort(points[:, 1]), [0.25, 1.0])

print("提取两个三角面的交线：验证通过")
