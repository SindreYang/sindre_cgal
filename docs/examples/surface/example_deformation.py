"""移动一个变形控制点而不移动 ROI 之外的点。"""

import numpy as np

from sindre_cgal.deformation import deform_mesh

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)
target = [[0.0, 0, 1.2]]
deformed = deform_mesh((vertices, faces), [2, 3], [3], target, method="arap")
np.testing.assert_allclose(deformed[3], target[0])
np.testing.assert_array_equal(deformed[:2], vertices[:2])
assert vertices[3, 2] == 1.0

print("移动一个变形控制点而不移动 ROI 之外的点：验证通过")
