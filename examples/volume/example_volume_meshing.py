"""把闭合三角外壳填成正向四面体单元。"""

import numpy as np

from sindre_cgal.volume_meshing import tetrahedralize_closed_surface

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)
nodes, cells, regions, boundary, patches = tetrahedralize_closed_surface((vertices, faces), cell_size=0.26)
assert len(cells) > 1 and len(regions) == len(cells)
assert len(boundary) == len(patches)
pieces = nodes[cells]
volume = np.linalg.det(pieces[:, 1:] - pieces[:, :1]) / 6
assert np.all(volume > 0)
np.testing.assert_allclose(volume.sum(), 1 / 6, atol=1e-8)

print("把闭合三角外壳填成正向四面体单元：验证通过")
