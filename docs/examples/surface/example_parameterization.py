"""把隆起的圆盘拓扑网格展开成 UV。"""

import numpy as np

from sindre_cgal.parameterization import parameterize_disk

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.5, 0.1]])
faces = np.array([[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]], dtype=np.int32)
uv = parameterize_disk((vertices, faces), method="mean_value")
assert uv.shape == (len(vertices), 2)
edge_a = uv[faces[:, 1]] - uv[faces[:, 0]]
edge_b = uv[faces[:, 2]] - uv[faces[:, 0]]
assert np.all(edge_a[:, 0] * edge_b[:, 1] - edge_a[:, 1] * edge_b[:, 0] > 0)

print("把隆起的圆盘拓扑网格展开成 UV：验证通过")
