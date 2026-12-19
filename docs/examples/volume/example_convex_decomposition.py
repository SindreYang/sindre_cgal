"""检验凸四面体分解后仍为一个凸件。"""

import numpy as np

from sindre_cgal.convex_decomposition import decompose_convex_pieces
from sindre_cgal.measure import mesh_volume

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)
pieces = decompose_convex_pieces((vertices, faces))
assert len(pieces) == 1
np.testing.assert_allclose(mesh_volume(pieces[0]), 1.0 / 6)

print("检验凸四面体分解后仍为一个凸件：验证通过")
