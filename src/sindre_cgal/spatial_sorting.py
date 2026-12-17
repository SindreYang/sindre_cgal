"""二维/三维、运行时高维和球面点的空间重排。"""
from operator import index

import numpy as np


def _options(method, pivot, hilbert_threshold, multiscale_threshold, ratio):
    if not isinstance(method, str) or method not in ("hilbert", "multiscale"):
        raise ValueError("Unknown spatial sorting method")
    if not isinstance(pivot, str) or pivot not in ("median", "middle"):
        raise ValueError("Unknown Hilbert pivot policy")

    def threshold(value):
        if value is None:
            return 0
        if isinstance(value, (bool, np.bool_)):
            raise TypeError("Threshold must be a positive int32 integer")
        value = index(value)
        if not 1 <= value <= np.iinfo(np.int32).max:
            raise ValueError("Threshold must be a positive int32 integer")
        return value

    if method == "hilbert" and (multiscale_threshold is not None or ratio is not None):
        raise ValueError("Prefix threshold and ratio require multiscale sorting")
    if ratio is None:
        fraction = 0.0
    else:
        fraction = float(ratio)
        if not 0. < fraction < 1.:
            raise ValueError("Multiscale ratio must be strictly between zero and one")
    return (method == "multiscale", pivot == "middle",
            threshold(hilbert_threshold), threshold(multiscale_threshold), fraction)


def get_spatial_sort_order(points, *, method="hilbert", pivot="median", hilbert_threshold=None,
                           multiscale_threshold=None, ratio=None):
    """返回二维或三维点的原始行号排列；重复、退化轴均可保留。

    hilbert_threshold 控制块内递归停止大小。multiscale_threshold 是前缀
    继续分层的最少元素数；ratio 是传入下一层的前缀比例。缺省采用 CGAL
    原生阈值，未配置时走原入口。相等位置不保证稳定顺序。
    """
    from ._spatial_sorting import get_order
    from ._spatial_sorting import get_order_configured

    opts = _options(method, pivot, hilbert_threshold, multiscale_threshold, ratio)
    rows = np.asarray(points, dtype=np.float64, order="C")
    if rows.ndim != 2 or rows.shape[1] not in (2, 3):
        raise ValueError("Expected Nx2 or Nx3 points")
    if not any(opts[2:]):
        return get_order(rows, *opts[:2])
    return get_order_configured(rows, *opts)


def get_spatial_sort_order_nd(points, *, method="hilbert", pivot="median", hilbert_threshold=None,
                              multiscale_threshold=None, ratio=None):
    """采用原生运行时维数的 Hilbert / 多尺度排序，支持 1..12 维。"""
    from ._spatial_sorting import get_order_nd

    rows = np.asarray(points, dtype=np.float64, order="C")
    if rows.ndim != 2:
        raise ValueError("Expected an NxD point matrix")
    return get_order_nd(rows, *_options(method, pivot, hilbert_threshold, multiscale_threshold, ratio))


def get_spherical_spatial_sort_order(points, *, center=(0., 0., 0.), squared_radius=1.,
                                     method="hilbert", pivot="median", hilbert_threshold=None,
                                     multiscale_threshold=None, ratio=None):
    """在给定球面上排序并保留原行号。不会将不在球上的点投影至球面。"""
    from ._spatial_sorting import get_order_sphere

    rows = np.asarray(points, dtype=np.float64, order="C")
    origin = np.asarray(center, dtype=np.float64, order="C")
    if rows.ndim != 2 or rows.shape[1] != 3 or origin.shape != (3,):
        raise ValueError("Expected Nx3 points and a three-coordinate center")
    return get_order_sphere(rows, origin, float(squared_radius),
                            *_options(method, pivot, hilbert_threshold, multiscale_threshold, ratio))
