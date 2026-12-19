"""用同向边配对描述莫比乌斯带。"""

import numpy as np

from sindre_cgal.generalized_polygon_gluings import analyze_generalized_polygon_gluings

# 一个四边形，将第 0 边与第 2 边按相同方向粘合。
surface = analyze_generalized_polygon_gluings([4], [[0, 2]], same_direction=True)
(component,) = surface.components
vertices, edges, faces, boundaries = component[:4]
assert vertices - edges + faces == 0 and boundaries == 1
np.testing.assert_array_equal(surface.boundary_steps, [[1, 1], [3, -1]])

print("用同向边配对描述莫比乌斯带：验证通过")
