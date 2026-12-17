"""原生 CGAL Alpha Wrap 轮廓重建。"""
import numpy as np


def alpha_wrap_2d(primitives, *, alpha, offset, cavity_points=None, allow_nonmanifold=False, keep_inner_components=False):
    """包围二维点集、线段汤或三角形汤，返回 [[外环, 孔, ...], ...]。

    primitives 的数组形状决定输入类型：(N, 2) 为点，(N, 2, 2) 为线段，
    (N, 3, 2) 为三角形。每个环为 float64 的 (K, 2) 坐标，首点不重复，
    外环逆时针，孔顺时针。输入不修改。

    alpha 影响细节与间隙保留，offset 影响轮廓到输入的距离；
    两者均为原坐标单位下的正有限长度，不是无损修复或固定距离偏移。
    允许输入重复点、相交的非退化线段或三角形，拒绝空输入和退化线/三角形。
    cavity_points 可选 (M,2) 的空腔内点，用于保留原本可能填平的孔；
    算法不能在给定尺寸下保留该处空腔时抛异常。
    allow_nonmanifold=True 关闭原生流形补全，输出轮廓可能在顶点相切，
    不允许边交叉或重叠。keep_inner_components=True 跳过原生内部外部
    分量清除，仅保留算法已生成的孤立外部口袋；不主动找孔，不能代替指定种子。
    两个选项默认关闭，原返回格式不变。
    """
    from sindre_cgal import _alpha_wrap_2

    if not all(isinstance(value, (bool, np.bool_)) for value in (allow_nonmanifold, keep_inner_components)):
        raise TypeError("allow_nonmanifold and keep_inner_components must be boolean")

    rows = np.asarray(primitives, dtype=np.float64, order="C")
    if not (
        rows.ndim == 2 and rows.shape[1:] == (2,)
        or rows.ndim == 3 and rows.shape[1:] in ((2, 2), (3, 2))
    ) or not len(rows):
        raise ValueError("Expected nonempty (N,2) points, (N,2,2) segments or (N,3,2) triangles")
    seeds = (
        np.empty((0, 2), dtype=np.float64)
        if cavity_points is None
        else np.asarray(cavity_points, dtype=np.float64, order="C")
    )
    if seeds.ndim != 2 or seeds.shape[1] != 2:
        raise ValueError("Expected (M,2) cavity points")
    return _alpha_wrap_2.wrap(
        rows.reshape(len(rows), -1), float(alpha), float(offset), seeds, allow_nonmanifold, keep_inner_components,
    )
