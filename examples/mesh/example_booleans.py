"""求两个闭合立方体的交集体积。"""

import numpy as np

from sindre_cgal.booleans import boolean_intersection_mesh_mesh
from sindre_cgal.measure import mesh_volume

vertices = np.array(
    [
        [0.0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ]
)
faces = np.array(
    [
        [0, 2, 1],
        [0, 3, 2],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [1, 2, 6],
        [1, 6, 5],
        [2, 3, 7],
        [2, 7, 6],
        [3, 0, 4],
        [3, 4, 7],
    ],
    dtype=np.int32,
)
# 第二个立方体沿 x 平移半个单位；交集是体积为 0.5 的长方体。
overlap = boolean_intersection_mesh_mesh((vertices, faces), (vertices + [0.5, 0, 0], faces))
np.testing.assert_allclose(mesh_volume(overlap), 0.5)
np.testing.assert_allclose(overlap[0][:, 0].min(), 0.5)

print("求两个闭合立方体的交集体积：验证通过")
