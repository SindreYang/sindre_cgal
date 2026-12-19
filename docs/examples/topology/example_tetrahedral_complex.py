"""验证两个四面体的公共面与相互邻接。"""

import numpy as np

from sindre_cgal.tetrahedral_complex import get_tetrahedral_incidence

vertices = np.array([[0.0, 0, -1], [0, 0, 1], [1, 0, 0], [0, 1, 0], [-1, 0, 0]])
cells = np.array([[0, 1, 2, 3], [0, 1, 3, 4]], dtype=np.int32)
faces, owners, _, neighbors, *_ = get_tetrahedral_incidence(vertices, cells)
assert len(faces) == 7
(shared,) = np.flatnonzero(owners[:, 1] >= 0)
assert set(faces[shared]) == {0, 1, 3}
np.testing.assert_array_equal(owners[shared], [0, 1])
assert 1 in neighbors[0] and 0 in neighbors[1]

print("验证两个四面体的公共面与相互邻接：验证通过")
