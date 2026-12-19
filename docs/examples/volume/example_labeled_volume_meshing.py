"""从同心球标量场生成带两种材料的体网格。"""

import numpy as np

from sindre_cgal.labeled_volume_meshing import generate_labeled_volume_mesh

n = 23
r2 = ((np.indices((n, n, n), dtype=float) / (n - 1) - 0.5) ** 2).sum(axis=0)
fields = np.stack((r2 - 0.175**2, r2 - 0.33**2))
# 第一层负号区域优先占据内球，第二层补外壳。
v, t, labels, _, regions = generate_labeled_volume_mesh(
    fields,
    material_ids=[11, 7],
    spacing=(1 / (n - 1),) * 3,
    cell_size=0.09,
    facet_size=0.065,
    facet_distance=0.005,
)
assert set(labels) == {7, 11} and set(map(tuple, regions)) == {(7, 0), (7, 11)}
corners = v[t]
volume = np.linalg.det(corners[:, 1:] - corners[:, :1]) / 6
np.testing.assert_allclose(volume[labels == 11].sum(), 4 * np.pi * 0.175**3 / 3, atol=0.003)
np.testing.assert_allclose(volume.sum(), 4 * np.pi * 0.33**3 / 3, atol=0.007)

print("从同心球标量场生成带两种材料的体网格：验证通过")
