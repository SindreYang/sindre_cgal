"""根据解析曲率在抛物柱面上定位脊线。"""

import numpy as np

from sindre_cgal.surface_ridges import RidgeType
from sindre_cgal.surface_ridges import get_surface_ridges

nx, ny = 8, 6
x, y = np.meshgrid(np.linspace(-0.8, 0.8, nx), np.linspace(0.0, 1.0, ny), indexing="ij")
x, y = x.ravel(), y.ravel()
vertices = np.column_stack((x, y, x * x / 2))
a = np.arange(len(x)).reshape(nx, ny)[:-1, :-1].ravel()
faces = np.vstack((np.column_stack((a, a + ny, a + ny + 1)), np.column_stack((a, a + ny + 1, a + 1))))
# z=x²/2 沿 y 不变，曲率沿 x 取极大值的位置为 x=0。
scale, zero = np.sqrt(1 + x * x), np.zeros_like(x)
k = np.column_stack((1 / scale**3, zero))
dk = np.column_stack((-3 * x / scale**6, zero))
d1 = np.column_stack((1 / scale, zero, x / scale))
d2 = np.column_stack((zero, np.ones_like(y), zero))
ridge, offsets, kind, *_ = get_surface_ridges((vertices, faces), k, dk, d1, d2, kind="max")
np.testing.assert_array_equal(kind, [RidgeType.MAX_ELLIPTIC])
np.testing.assert_array_equal(offsets, [0, 11])
np.testing.assert_allclose(ridge[:, 0], 0.0, atol=1e-13)
np.testing.assert_allclose(np.sort(ridge[:, 1]), np.linspace(0, 1, 11))

print("根据解析曲率在抛物柱面上定位脊线：验证通过")
