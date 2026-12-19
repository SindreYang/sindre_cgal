"""为两条相交线段保留输入曲线与拆分边的对应关系。"""

import numpy as np

from sindre_cgal.arrangement_history import ArrangementHistory2

arr = ArrangementHistory2([[0, -2, 0, 2, 0]])  # 0 表示线段
arr.insert_curves([[0, 0, -1, 0, 1]])
offsets = arr.get_history().curve_edge_offsets
assert offsets.tolist() == [0, 2, 4]
print("每条输入线段产生的边数：", np.diff(offsets))
