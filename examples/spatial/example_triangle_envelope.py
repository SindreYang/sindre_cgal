"""计算两个三角面在指定平面位置的上包络高度。"""

import numpy as np

from sindre_cgal.triangle_envelope import TriangleEnvelope3

xy = np.array([[0.0, 0], [4, 0], [0, 4]])
vertices = np.vstack((np.c_[xy, xy[:, 0]], np.c_[xy, 2 - xy[:, 0]]))
faces = np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int32)
envelope = TriangleEnvelope3(vertices, faces, upper=True)
z, _, offsets, sources = envelope.evaluate([[0.5, 0.5], [1.0, 1.0], [2.0, 1.0]])
np.testing.assert_allclose(z, [1.5, 1.0, 2.0])
assert [sources[a:b].tolist() for a, b in zip(offsets[:-1], offsets[1:])] == [[1], [0, 1], [0]]

print("计算两个三角面在指定平面位置的上包络高度：验证通过")
