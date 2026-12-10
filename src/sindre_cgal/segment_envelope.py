"""二维线段的下包络和上包络。"""
import numpy as np


def get_segment_envelope(segments, *, side="lower"):
    """返回 (intervals, events, interval_offsets, interval_ids, event_offsets, event_ids)。

    输入 (N,2,2) 为线段两端点。intervals 为 (E,2,2) 的非空开区间段，
    按 x 排序；events 为精确 x 位置的 (x,y) 极值点，包括孤立的垂直线段。
    某条区间端部坐标可与事件值不同，不连接间隙和跳变。两组 CSR
    返回全部并列的原始行号。内部精确，输出为 float64；拒绝零长度线段。
    """
    from ._segment_envelope import envelope

    if not isinstance(side, str) or side not in ("lower", "upper"):
        raise ValueError("Expected 'lower' or 'upper'")
    rows = np.asarray(segments,dtype=np.float64,order="C")
    if rows.ndim != 3 or rows.shape[1:] != (2,2):
        raise ValueError("Expected Nx2x2 segments")
    e,v,eo,ei,vo,vi = envelope(rows.reshape(-1,4),side=="lower")
    return e.reshape(-1,2,2),v,eo,ei,vo,vi
