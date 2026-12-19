"""用区域增长区分两条互相平行的点带。"""

import numpy as np

from sindre_cgal.shape_region_modes import detect_pointset_regions

x = np.linspace(-1, 1, 30)
points = np.vstack((np.c_[x, x * 0], np.c_[x, x * 0 + 5]))
normals = np.tile([0.0, 1.0], (len(points), 1))
labels, lines = detect_pointset_regions(points, normals, primitive="line", max_distance=1e-8, neighbors=8, min_region_size=5)
assert len(lines) == 2 and labels[0] != labels[-1]
print("识别到的直线数：", len(lines))
