"""按脱模方向寻找可通过的正方形边。"""

import numpy as np

from sindre_cgal.planar_mold_casting import get_mold_pullout_edges

polygon = np.array([[0.0, 0], [1, 0], [1, 1], [0, 1]])
directions = np.array([[0.0, -1], [1, 0], [0, 1], [-1, 0], [1, 1]])
edge_ids = get_mold_pullout_edges(polygon, directions)
# 四个轴向各对应一条边，斜向不能从单一边脱出。
np.testing.assert_array_equal(edge_ids, [0, 1, 2, 3, -1])

print("按脱模方向寻找可通过的正方形边：验证通过")
