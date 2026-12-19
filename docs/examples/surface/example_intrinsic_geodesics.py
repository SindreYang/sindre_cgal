"""用内蕴 Delaunay 热法估计平面上的距离。"""

import numpy as np

from sindre_cgal.intrinsic_geodesics import get_intrinsic_heat_geodesic_distances

n = 31
vertices = np.array([(x, y, 0.0) for y in range(n) for x in range(n)])
faces = []
for y in range(n - 1):
    for x in range(n - 1):
        i = y * n + x
        faces.extend(([i, i + 1, i + n + 1], [i, i + n + 1, i + n]))
faces = np.asarray(faces, dtype=np.int32)
vertices[:, 0] += 0.8 * vertices[:, 1]
source = n * (n // 2) + n // 2
distances = get_intrinsic_heat_geodesic_distances((vertices, faces), source)
reference = np.linalg.norm(vertices - vertices[source], axis=1)
away = reference > 2
assert distances[source] == 0.0
relative_error = np.abs(distances[away] - reference[away]) / reference[away]
assert relative_error.mean() < 0.08

print("用内蕴 Delaunay 热法估计平面上的距离：验证通过")
