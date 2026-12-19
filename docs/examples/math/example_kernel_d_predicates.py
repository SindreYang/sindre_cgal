"""在很小的长度尺度上仍精确判别四维单纯形方向。"""

import numpy as np

from sindre_cgal.kernel_d_predicates import get_simplex_orientation

simplex = np.vstack((np.zeros(4), np.eye(4))) * 1e-100
swapped = simplex[[0, 2, 1, 3, 4]]
degenerate = simplex[[0, 1, 1, 3, 4]]
# 直接浮点行列式可能下溢；精确谓词仍区分正向、反向和退化。
np.testing.assert_array_equal(get_simplex_orientation(np.stack((simplex, swapped, degenerate))), [1, -1, 0])

print("在很小的长度尺度上仍精确判别四维单纯形方向：验证通过")
