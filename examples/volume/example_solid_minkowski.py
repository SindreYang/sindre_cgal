"""计算两个同向四面体的实体闵可夫斯基和。"""

import numpy as np

from sindre_cgal.measure import mesh_volume
from sindre_cgal.solid_minkowski import get_minkowski_sum

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)
# 一个四面体是另一个的两倍，闵可夫斯基和的线长是原形的三倍。
result = get_minkowski_sum((vertices, faces), (vertices * 2, faces))
np.testing.assert_allclose(mesh_volume(result), (3**3) / 6.0)
np.testing.assert_allclose(result[0].max(axis=0), [3.0, 3.0, 3.0])

print("计算两个同向四面体的实体闵可夫斯基和：验证通过")
