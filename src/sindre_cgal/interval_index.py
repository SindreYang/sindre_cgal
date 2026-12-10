"""可复用的一维区间包含查询。"""

import numpy as np


def _interval_arrays(intervals, closed):
    """统一构造和增量插入的输入校验。"""
    bounds = np.asarray(intervals, dtype=np.float64, order="C")
    if bounds.ndim != 2 or bounds.shape[1] != 2:
        raise ValueError("Expected an (N,2) interval array")
    closure = np.asarray(closed)
    if closure.shape == (2,):
        closure = np.broadcast_to(closure, bounds.shape)
    if closure.shape != bounds.shape or closure.dtype.kind != "b":
        raise ValueError("Expected two booleans or one pair of booleans per interval")
    return bounds, np.asarray(closure, dtype=np.int32, order="C")


class IntervalIndex:
    """构造 CGAL 区间跳表，使用 float64 端点与原始区间行号。

    intervals 为 (N,2)，每行起点不大于终点。closed 可设为长度 2 的
    布尔序列，统一指定左、右端点是否闭合；也可传入 (N,2) 布尔数组
    分别设置每行。默认双闭。起终点相同且任一端开口时为空区间，
    仍保留该行索引但不会命中。重复区间的不同原始行均会返回。

    支持增量插入和删除，已有区间编号不随更新改变；输入数组不会被更改。
    已删除编号保留为标记，长期大量增删时可重建索引释放这些标记。
    """

    def __init__(self, intervals, *, closed=(True, True)):
        from sindre_cgal import _interval_index

        self._index = _interval_index.IntervalIndex(*_interval_arrays(intervals, closed))

    def insert(self, intervals, *, closed=(True, True)):
        """插入区间批次，返回每一行的新 int32 编号；编号递增且不复用。"""
        return self._index.insert(*_interval_arrays(intervals, closed))

    def remove(self, ids):
        """删除一维整数编号数组中的区间；不存在、已删除或重复编号均拒绝。"""
        rows = np.asarray(ids)
        if (rows.ndim != 1 or (rows.size and (rows.dtype.kind not in "iu"
                or rows.min() < 0 or rows.max() > np.iinfo(np.int32).max))):
            raise ValueError("Expected a one-dimensional array of valid integer IDs")
        self._index.remove(np.asarray(rows, dtype=np.int32, order="C"))

    def get_containing(self, points):
        """返回 (offsets, interval_ids)，均为 int32 一维数组。

        points 必须为长度 M 的有限坐标数组。第 i 个点的命中区间为
        interval_ids[offsets[i]:offsets[i+1]]，按原始行号排序且去重。
        offsets 长度 M+1，无命中时两相邻偏移相同。
        """
        q = np.asarray(points, dtype=np.float64, order="C")
        if q.ndim != 1:
            raise ValueError("Expected a one-dimensional query array")
        return self._index.query(q)
