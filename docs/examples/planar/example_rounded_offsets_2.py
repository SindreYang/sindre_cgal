"""对正方形做半径为一的外扩并保留圆弧。"""

import numpy as np

from sindre_cgal.rounded_offsets_2 import approximated_disk_offset

ring = np.array([[0.0, 0], [4, 0], [4, 4], [0, 4]])
regions = approximated_disk_offset([ring], 1.0, error_bound=1e-5)
assert len(regions) == 1 and len(regions[0]) == 1
kinds, geometry = regions[0][0]
assert np.count_nonzero(kinds == 0) == 4 and np.count_nonzero(kinds != 0) == 4
arcs = geometry[kinds != 0]
np.testing.assert_allclose(arcs[:, 6], 1.0)
np.testing.assert_allclose(np.linalg.norm(arcs[:, :2] - arcs[:, 4:6], axis=1), 1.0)

print("对正方形做半径为一的外扩并保留圆弧：验证通过")
