"""批量二维线段相交、切分和像素舍入。"""
import numpy as np


def _pairs(segments):
    pairs = np.asarray(segments, dtype=np.float64, order="C")
    if pairs.ndim != 3 or pairs.shape[1:] != (2, 2):
        raise ValueError("Expected an array of shape (N, 2, 2)")
    return pairs.reshape(-1, 4)


def has_segment_intersections(segments, *, include_shared_endpoints=False):
    """用扫描线判定任意一对线段相交；默认不计两端点恰好相接。"""
    from sindre_cgal import _segment_sweep

    return _segment_sweep.intersects(_pairs(segments), include_shared_endpoints)


def get_segment_intersection_points(segments, *, include_endpoints=False):
    """返回 N×2 精确扫描得到的事件点；默认省略仅共享端点。

    include_endpoints=True 会包含所有输入端点。
    若需要实际的重叠子段，使用 split_segments_at_intersections。
    """
    from sindre_cgal import _segment_sweep

    return _segment_sweep.events(_pairs(segments), include_endpoints)


def split_segments_at_intersections(segments, *, keep_overlaps=False):
    """在交点及重叠边界处切分，返回 N×2×2 线段，无来源索引。

    默认合并重叠子段；keep_overlaps=True 时保留重数。内部精确构造，
    转 float64 后不同事件若坍缩为同一点会抛异常。
    """
    from sindre_cgal import _segment_sweep

    return _segment_sweep.split(_pairs(segments), keep_overlaps).reshape(-1, 2, 2)


def snap_round_segments(segments, pixel_size, *, iterated=True, integer_grid=False):
    """将每条线段变为穿过像素中心的折线，列表顺序与输入线段一致。

    默认迭代像素舍入，iterated=False 使用普通像素舍入。像素边长使用
    原坐标单位。integer_grid=True 返回 int64 像素格索引 (i, j)，
    对应物理坐标 ((i + 0.5) * pixel_size, (j + 0.5) * pixel_size)。完全落入同一像素的线段返回单点而不是丢弃。
    """
    from sindre_cgal import _snap_rounding

    paths = _snap_rounding.snap(_pairs(segments), pixel_size, iterated, integer_grid)
    return [path.astype(np.int64) for path in paths] if integer_grid else paths
