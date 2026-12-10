"""索引一组轴对齐盒，供多批点反查其所在盒。"""

import numpy as np


class BoxIndex:
    """静态 2D/3D/4D 包围盒分层线段树，用于多次点包含查询。

    boxes 为有限的 (N,2,D) 数组，每个盒的两行是最小角和最大角。
    topology="closed" 包含边界并允许零宽度；"half_open" 表示各轴
    [min,max)，某一轴零宽度即为空盒。不同原始行中的重合盒分别返回。

    数据不会被修改；建树后不可变。多层索引的内存随盒数和维数增长，
    适合反复查询同一批盒，区别于一次性盒对相交查询。
    """

    def __init__(self, boxes, *, topology="closed"):
        from sindre_cgal import _box_index

        bounds = np.asarray(boxes, dtype=np.float64, order="C")
        if bounds.ndim != 3 or bounds.shape[1] != 2 or bounds.shape[2] not in (2, 3, 4):
            raise ValueError("Expected boxes of shape (N,2,D), D = 2, 3 or 4")
        if not isinstance(topology, str) or topology not in ("closed", "half_open"):
            raise ValueError("topology must be 'closed' or 'half_open'")
        self._index = _box_index.BoxIndex(bounds.reshape(len(bounds), 2*bounds.shape[2]), topology == "closed")

    def get_containing(self, points):
        """返回 int32 的 (offsets, box_ids)，用 offsets 切分每个点的命中盒。

        points 为 (M,D) 形状、与建树盒维数相同的有限坐标。第 i 个查询
        的命中是 box_ids[offsets[i]:offsets[i+1]]，按原始行号排序且无重复。
        """
        q = np.asarray(points, dtype=np.float64, order="C")
        if q.ndim != 2:
            raise ValueError("Expected an (M,D) point query array")
        return self._index.get_containing(q)
