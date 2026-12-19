"""识别经比例缩放仍代表同一几何直线的平面系数。"""

import numpy as np

from sindre_cgal.canonical_hyperplanes import get_hyperplane_keys

rows = np.array([[1.0, -2, 0], [-2, 4, 0], [0, 2, -4]])
unsigned = get_hyperplane_keys(rows)
oriented = get_hyperplane_keys(rows, oriented=True)
assert unsigned.tolist() == [[1, -2, 0], [1, -2, 0], [0, 1, -2]]
assert oriented[1].tolist() == [-1, 2, 0]  # 选择有向时保留相反法向。

print("识别经比例缩放仍代表同一几何直线的平面系数：验证通过")
