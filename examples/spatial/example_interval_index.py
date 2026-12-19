"""在区间索引中区分开端点和闭端点。"""

import numpy as np

from sindre_cgal.interval_index import IntervalIndex

intervals = np.array([[1.0, 2], [2, 3]])
index = IntervalIndex(intervals, closed=(True, False))
offsets, ids = index.get_containing([0.5, 1, 2, 3])
hits = [ids[a:b].tolist() for a, b in zip(offsets[:-1], offsets[1:])]
assert hits == [[], [0], [1], []]

print("在区间索引中区分开端点和闭端点：验证通过")
