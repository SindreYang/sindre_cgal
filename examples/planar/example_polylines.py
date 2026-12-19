"""简化相交折线且保留公共交点。"""

import numpy as np

from sindre_cgal.polylines import simplify_planar_polylines

horizontal = np.array([[-1.0, 0], [-0.5, 0], [0.5, 0], [1, 0]])
vertical = horizontal[:, ::-1]
a, b = simplify_planar_polylines([horizontal, vertical], 0.01)
np.testing.assert_allclose(a, [[-1, 0], [0, 0], [1, 0]])
np.testing.assert_allclose(b, [[0, -1], [0, 0], [0, 1]])

print("简化相交折线且保留公共交点：验证通过")
