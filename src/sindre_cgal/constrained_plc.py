"""对一般多面体线性复形 (PLC) 使用 CGAL 原生共形约束四面体剖分。"""

from typing import NamedTuple

import numpy as np

from .triangulation_3 import _coordinates
from .triangulation_3 import _one_id


class PLCFacets(NamedTuple):
    """原生约束子三角片及其约束号和调用方标签。"""

    faces: np.ndarray
    constraint_ids: np.ndarray
    patch_ids: np.ndarray


class ConstrainedPLC:
    """接受不必闭合的真正多边形汤，可让共享标签的共面片形成同一约束。

    不补洞、修复或猜测内部体积。kernel='exact' 使用精确几何构造，
    结果仍为 float64；kernel='inexact' 使用原生精确谓词和浮点构造。
    """

    def __init__(self, points, polygons, *, patch_ids=None, kernel="inexact"):
        from . import _constrained_plc as native

        if kernel == "exact":
            backend = native.ExactConstrainedPLC
        elif kernel == "inexact":
            backend = native.ConstrainedPLC
        else:
            raise ValueError("Expected kernel='exact' or 'inexact'")
        starts = [0]
        flat = []
        limit = np.iinfo(np.int32).max
        for face in polygons:
            ids = np.asarray(face)
            if (ids.ndim != 1 or len(ids) < 3 or ids.dtype.kind not in "iu"
                    or ids.min() < 0 or ids.max() >= limit or len(flat) + len(ids) >= limit):
                raise ValueError("Expected PLC polygons with at least three nonnegative int32 IDs")
            flat.extend(ids.tolist())
            starts.append(len(flat))
        if patch_ids is None:
            patches = np.empty(0, dtype=np.int32)
        else:
            labels = np.asarray(patch_ids)
            if (labels.shape != (len(starts) - 1,) or labels.dtype.kind not in "iu"
                    or (labels.size and (labels.min() < 0 or labels.max() >= limit))):
                raise ValueError("Expected one nonnegative int32 label per PLC polygon")
            patches = np.asarray(labels, dtype=np.int32, order="C")
        self._native = backend(
            _coordinates(points), np.array(flat, dtype=np.int32), np.array(starts, dtype=np.int32), patches,
        )

    def get_vertices(self):
        """返回 (XYZ, 原始输入行号)；原生 Steiner 新点的原编号为 -1。"""
        return self._native.get_vertices()

    def get_cells(self):
        """返回所有有限四面体，未标注为实体内外。"""
        return self._native.get_cells()

    def get_constrained_facets(self):
        """遍历原生约束三角片，同时返回约束序号和调用方标签。"""
        return PLCFacets(*self._native.get_constrained_facets())

    def get_constrained_facet_count(self):
        """返回原生约束三角片数量，不必先获取三角面数组。"""
        return self._native.get_constrained_facet_count()

    def get_facet_constraint(self, cell, opposite):
        """在已保存的剖分上查询胞元一侧，返回 (是否受约束, 约束号, 标签)。"""
        return self._native.get_facet_constraint(_one_id(cell), _one_id(opposite))

    def is_valid(self):
        """检查底层 CGAL 剖分与原生约束数据是否有效。"""
        return self._native.is_valid()

    def is_conforming(self):
        """检查原生约束是否符合共形条件。"""
        return self._native.is_conforming()
