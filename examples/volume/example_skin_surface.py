"""将一个带权中心变为近似球面网格。"""

import numpy as np

from sindre_cgal.skin_surface import generate_skin_surface

center = np.array([[1.5, 2.0, -1.0]])
# 球权重是半径的平方。
vertices, faces, components = generate_skin_surface(center, [1.44], shrink_factor=0.5, subdivisions=1)
assert len(faces) > 0 and len(set(components)) == 1
np.testing.assert_allclose(np.linalg.norm(vertices - center, axis=1), 1.2, atol=0.0013)

print("将一个带权中心变为近似球面网格：验证通过")
