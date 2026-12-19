"""在三角片内按均匀分布采样并跟踪原始面。"""

import numpy as np

from sindre_cgal.simplex_sampling import sample_triangle_mesh

vertices = np.array([[0.0, 0], [1, 0], [0, 1]])
faces = np.array([[0, 1, 2]], dtype=np.int32)
points, source_faces = sample_triangle_mesh(vertices, faces, 4096, seed=13)
assert np.all(points >= -1e-14) and np.all(points.sum(axis=1) <= 1 + 1e-14)
np.testing.assert_array_equal(source_faces, 0)
np.testing.assert_allclose(points.mean(axis=0), [1 / 3, 1 / 3], atol=0.025)

print("在三角片内按均匀分布采样并跟踪原始面：验证通过")
