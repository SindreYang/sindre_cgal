"""轴对齐盒的批量重叠查询。"""

import numpy as np


def get_box_overlap_pairs(boxes, other=None, *, topology="closed"):
    """返回重叠盒对的原始行号，按字典序排列且无重复。

    盒数组形状为 (N,2,D)，其中每个盒由最小角、最大角两行坐标组成，
    D 可为 1 至 4，坐标按 float64 比较。
    省略 other 时只返回同集合中的 i < j；传入 other 时返回左、右
    集合的全部匹配（即使两数组相同，也包括对应行之间的匹配）。

    closed 包含边界相触，可使用零宽度盒；half_open 为 [min, max)，
    任意轴零宽度即为空盒。坐标必须有限且 min <= max。
    输出为 (K,2) int32 数组，最坏情况下 K 随输入二次增长。
    """
    from compas_cgal import _box_intersection

    def as_bounds(values):
        a = np.asarray(values, dtype=np.float64, order="C")
        if a.ndim != 3 or a.shape[1] != 2 or a.shape[2] not in (1, 2, 3, 4):
            raise ValueError("Expected an (N,2,D) box array with 1 <= D <= 4")
        return a.reshape(len(a), 2 * a.shape[2])

    if not isinstance(topology, str) or topology not in ("closed", "half_open"):
        raise ValueError("topology must be 'closed' or 'half_open'")
    left = as_bounds(boxes)
    single = other is None
    right = np.empty((0, left.shape[1])) if single else as_bounds(other)
    if left.shape[1] != right.shape[1]:
        raise ValueError("Box dimensions must match")
    return _box_intersection.intersect(left, right, single, topology == "closed")
