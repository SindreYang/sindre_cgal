"""用包围盒索引追溯共享边界上的候选盒。"""

import numpy as np

from sindre_cgal.box_index import BoxIndex

boxes = np.array([[[0.0, 0.0], [1, 1]], [[1.0, 1.0], [2, 2]]])
index = BoxIndex(boxes, topology="closed")
offsets, ids = index.get_containing([[0.5, 0.5], [1.0, 1.0], [5, 5]])
hits = [ids[a:b].tolist() for a, b in zip(offsets[:-1], offsets[1:])]
assert hits == [[0], [0, 1], []]  # 点恰在两个闭盒的公共顶点。

print("用包围盒索引追溯共享边界上的候选盒：验证通过")
