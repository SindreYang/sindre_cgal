"""提取立方体中间高度的闭合截线。"""

import numpy as np

from sindre_cgal.slicer import slice_mesh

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
curves = slice_mesh((vertices, faces), [([0, 0, 0.5], [0, 0, 1])])
assert len(curves) == 1
curve = np.asarray(curves[0])
np.testing.assert_allclose(curve[:, 2], 0.5)
np.testing.assert_allclose(curve[0], curve[-1])
np.testing.assert_allclose(np.linalg.norm(np.diff(curve, axis=0), axis=1).sum(), 4.0)

print("提取立方体中间高度的闭合截线：验证通过")
