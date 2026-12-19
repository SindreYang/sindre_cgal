"""区分环面上的绕行回路和局部三角面回路。"""

import numpy as np

from sindre_cgal.surface_cycle_topology import SurfaceCycleTopology

m, n = 8, 6
vertices, faces = [], []
for i in range(m):
    for j in range(n):
        u, w = 2 * np.pi * i / m, 2 * np.pi * j / n
        vertices.append([(3 + np.cos(w)) * np.cos(u), (3 + np.cos(w)) * np.sin(u), np.sin(w)])
        a, b = i * n + j, ((i + 1) % m) * n + j
        c, d = ((i + 1) % m) * n + (j + 1) % n, i * n + (j + 1) % n
        faces.extend(([a, b, c], [a, c, d]))
topology = SurfaceCycleTopology(vertices, faces)
assert not topology.is_contractible([*range(n), 0])
assert topology.is_contractible([*faces[0], faces[0][0]])

print("区分环面上的绕行回路和局部三角面回路：验证通过")
