"""分别包裹两个相隔的二维点簇。"""

import numpy as np

from sindre_cgal.alpha_wrapping import alpha_wrap_2d

cluster = np.array([[0.0, 0], [0.2, 0], [0.2, 0.2], [0, 0.2]])
regions = alpha_wrap_2d(np.vstack((cluster, cluster + 6)), alpha=0.45, offset=0.06)
assert len(regions) == 2
rings = sorted((region[0] for region in regions), key=lambda ring: ring[:, 0].mean())
for ring, expected in zip(rings, [cluster, cluster + 6]):
    # alpha wrap 允许向外偏移，不是逐点原样输出。
    assert np.all(ring.min(axis=0) < expected.min(axis=0))
    assert np.all(ring.max(axis=0) > expected.max(axis=0))
assert rings[0][:, 0].max() < rings[1][:, 0].min()

print("分别包裹两个相隔的二维点簇：验证通过")
