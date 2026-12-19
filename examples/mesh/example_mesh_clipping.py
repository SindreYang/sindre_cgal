"""在 x 等于四分之一处裁剪并封闭截口。"""

import numpy as np

from sindre_cgal.measure import mesh_volume
from sindre_cgal.mesh_clipping import clip_mesh_plane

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
# [a,b,c,d] 描述 ax+by+cz+d=0，负侧保留 x≤0.25。
clipped = clip_mesh_plane((vertices, faces), [1, 0, 0, -0.25], keep="negative", cap=True)
np.testing.assert_allclose(mesh_volume(clipped), 0.25)
np.testing.assert_allclose(clipped[0][:, 0].max(), 0.25)

print("在 x 等于四分之一处裁剪并封闭截口：验证通过")
