"""在属二 Bolza 商曲面上剖分并保留输入点。"""

import numpy as np

from sindre_cgal.bolza_triangulation import get_bolza_delaunay

angles = np.pi / 4 * np.arange(8)
sites = 0.6 * np.column_stack((np.cos(angles), np.sin(angles)))
mesh = get_bolza_delaunay(sites)
np.testing.assert_allclose(mesh.vertices[mesh.input_vertices], sites)
v, f = len(mesh.vertices), len(mesh.faces)
assert v - (3 * f // 2) + f == -2  # 闭合属二曲面的欧拉示性数。
assert np.all(mesh.neighbors >= 0)

print("在属二 Bolza 商曲面上剖分并保留输入点：验证通过")
