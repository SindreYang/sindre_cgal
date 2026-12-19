"""精确计算超出 int64 的有向格点单纯形体积。"""

import numpy as np

from sindre_cgal.lattice_volumes import get_lattice_simplex_volumes

scale = 2**32
simplex = np.vstack((np.zeros(3, dtype=np.int64), scale * np.eye(3, dtype=np.int64)))
dims = get_lattice_simplex_volumes(np.stack((simplex, simplex[[0, 2, 1, 3]])))
# 返回格点整数归一化体积，即三维中的 6 倍几何有向体积。
assert dims.tolist() == [scale**3, -(scale**3)]

print("精确计算超出 int64 的有向格点单纯形体积：验证通过")
