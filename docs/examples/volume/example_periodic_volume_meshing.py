"""在周期边界上连续网格化一个球形区域。"""

import numpy as np

from sindre_cgal.periodic_volume_meshing import generate_periodic_volume_mesh

n, radius = 18, 0.245
xyz = np.indices((n, n, n), dtype=float) / n
center = np.array([0.96, 0.45, 0.64])[:, None, None, None]
delta = (xyz - center + 0.5) % 1.0 - 0.5
field = (delta * delta).sum(axis=0) - radius**2
v, t, shifts, materials, _, _, pairs = generate_periodic_volume_mesh(
    field,
    cell_size=0.10,
    facet_size=0.075,
    facet_distance=0.006,
)
assert np.any(shifts != 0) and set(materials) == {1, 2}
assert set(map(tuple, pairs)) == {(1, 2)}
corners = v[t] + shifts
volumes = np.linalg.det(corners[:, 1:] - corners[:, :1]) / 6
np.testing.assert_allclose(volumes.sum(), 1.0, atol=1e-10)
np.testing.assert_allclose(volumes[materials == 1].sum(), 4 * np.pi * radius**3 / 3, atol=0.009)

print("在周期边界上连续网格化一个球形区域：验证通过")
