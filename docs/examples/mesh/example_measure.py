"""计算直角三角形的面积。"""

import numpy as np

from sindre_cgal.measure import mesh_area

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
faces = np.array([[0, 1, 2]], dtype=np.int32)
area = mesh_area((vertices, faces))
np.testing.assert_allclose(area, 0.5)

print("计算直角三角形的面积：验证通过")
