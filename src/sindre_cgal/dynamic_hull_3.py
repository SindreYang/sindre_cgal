"""可原生插入、删除及导出边界面的三维 Delaunay 凸包。"""

import numpy as np

from .convex_hull_3 import _coordinates


class DelaunayHull3:
    """保留原生 Delaunay 三角剖分。站点编号稳定、删除后不复用。"""

    def __init__(self, points):
        from ._dynamic_hull_3 import DynamicHull

        self._native = DynamicHull(_coordinates(points))

    def insert(self, points):
        """批量添加互异有限站点，返回稳定编号。预检失败不改变已有站点。"""
        return self._native.insert(_coordinates(points))

    def remove(self, ids):
        """按稳定编号删除站点，拒绝未知及重复编号。"""
        values = np.asarray(ids)
        if (values.ndim != 1 or values.dtype.kind not in "iu"
                or (values.size and (values.min() < 0 or values.max() >= np.iinfo(np.int32).max))):
            raise ValueError("Expected nonnegative int32 site IDs")
        self._native.remove(np.asarray(values, dtype=np.int32, order="C"))

    def get_dimension(self):
        """返回当前仿射维数；空输入为 -1。"""
        return self._native.get_dimension()

    def get_sites(self):
        """当前活动站点编号与 XYZ 坐标快照，不改变原生状态。"""
        return self._native.get_sites()

    def get_faces(self):
        """返回闭凸包的朝外三角面，引用稳定编号；低维返回空三角面。"""
        return self._native.get_faces()
