"""用一个 VSA 平面代理概括平面网格。"""

import numpy as np

from sindre_cgal.surface_approximation import approximate_surface_vsa

n = 5
vertices = np.array([(x, y, 0.0) for y in range(n) for x in range(n)])
faces = []
for y in range(n - 1):
    for x in range(n - 1):
        i = y * n + x
        faces.extend(([i, i + 1, i + n + 1], [i, i + n + 1, i + n]))
faces = np.asarray(faces, dtype=np.int32)
vertices[:, 2] = 2.0
data = approximate_surface_vsa((vertices, faces), max_proxies=1)
np.testing.assert_array_equal(data.face_labels, np.zeros(len(faces), dtype=int))
np.testing.assert_allclose(data.proxy_normals, [[0, 0, 1]], atol=1e-12)
assert data.mesh is None  # 未请求重建时仅返回面标记与代理。

print("用一个 VSA 平面代理概括平面网格：验证通过")
