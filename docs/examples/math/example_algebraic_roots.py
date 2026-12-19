"""为一元多项式的无理根计算浮点包围区间。"""

import numpy as np

from sindre_cgal.algebraic_roots import get_real_root_intervals

# 以从低次到高次的系数表示 x²-2。
bounds, multiplicities = get_real_root_intervals([-2, 0, 1])
np.testing.assert_array_equal(multiplicities, [1, 1])
assert np.all(bounds[:, 0] <= [-np.sqrt(2.0), np.sqrt(2.0)])
assert np.all(bounds[:, 1] >= [-np.sqrt(2.0), np.sqrt(2.0)])
np.testing.assert_array_equal(np.nextafter(bounds[:, 0], np.inf), bounds[:, 1])

print("为一元多项式的无理根计算浮点包围区间：验证通过")
