"""将略有歪斜的闭合轮廓规整为直角。"""

import numpy as np

from sindre_cgal.shape_regularization import regularize_contour_2d

ring = np.array([[0.0, 0.0], [3.0, 0.05], [3.03, 2.0], [0.02, 1.99]])
regular = regularize_contour_2d(ring, max_offset=0.08, method="longest")
assert len(regular) == 4
edges = np.roll(regular, -1, axis=0) - regular
dot_products = np.einsum("ij,ij->i", edges, np.roll(edges, -1, axis=0))
np.testing.assert_allclose(dot_products, 0.0, atol=1e-10)

print("将略有歪斜的闭合轮廓规整为直角：验证通过")
