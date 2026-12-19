"""对闭合四面体做约束剖分并核对内部体积。"""

import numpy as np

from sindre_cgal.constrained_tetrahedralization import get_constrained_tetrahedralization

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)
nodes, cells, inside, boundary, sources, _ = get_constrained_tetrahedralization((vertices, faces))
solids = nodes[cells[inside]]
assert len(solids) > 0
np.testing.assert_allclose(np.linalg.det(solids[:, 1:] - solids[:, :1]).sum() / 6, 1 / 6)
assert len(boundary) == len(sources)
assert set(sources) == set(range(len(faces)))

print("对闭合四面体做约束剖分并核对内部体积：验证通过")
