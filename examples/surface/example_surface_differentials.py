"""拟合抛物面的局部主曲率。"""

import numpy as np

from sindre_cgal.surface_differentials import fit_surface_jet

x, y = np.meshgrid(np.linspace(-0.1, 0.1, 9), np.linspace(-0.12, 0.12, 11))
samples = np.column_stack((x.ravel(), y.ravel(), (2 * x * x + y * y).ravel()))
# 第一个采样点是计算局部量的位置。
samples = np.vstack(([0.0, 0, 0], samples[np.any(samples != 0, axis=1)]))
origin, frame, coefficients, _ = fit_surface_jet(samples, [0, 0, 1])
np.testing.assert_allclose(origin, [0, 0, 0], atol=1e-12)
np.testing.assert_allclose(frame[2], [0, 0, 1], atol=1e-10)
np.testing.assert_allclose(coefficients, [4, 2], rtol=1e-7)

print("拟合抛物面的局部主曲率：验证通过")
