"""计算平面三角形两个顶点之间的表面距离。"""

import numpy as np

from sindre_cgal.geodesics_exact_sqrt import get_exact_sqrt_geodesic_distances

vertices = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 4.0, 0.0]])
faces = np.array([[0, 1, 2]], dtype=np.int32)
distance = get_exact_sqrt_geodesic_distances((vertices, faces), [1], [2])
np.testing.assert_allclose(distance, [5.0])
print("表面距离：", distance[0])
