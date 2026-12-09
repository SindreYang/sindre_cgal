"""二维散点自然邻域插值。"""

import numpy as np

from ._interpolation_2 import NaturalNeighbor2

__all__ = ["NaturalNeighborInterpolator2D"]


class NaturalNeighborInterpolator2D:
    """从 (N,2) 非共线、互不重复的有限点建立可复用的插值器。"""

    def __init__(self, sites):
        sites = np.asarray(sites, dtype=np.float64, order="C")
        self._native = NaturalNeighbor2(sites)
        self._site_count = sites.shape[0]

    def get_weights(self, queries):
        """返回 (offsets, indices, weights)，按查询存储压缩行权重。

        第 i 个查询由 offsets[i]:offsets[i+1] 确定范围。indices 为
        原站点行号，weights 为在原生精确算术中归一化后的 float64 权重。
        凸包边界可求值，凸包外为空行，不做外推。
        """
        Q = np.asarray(queries, dtype=np.float64, order="C")
        return self._native.get_weights(Q)

    def interpolate(self, queries, values):
        """插值 (N,) 标量或 (N,K) 多通道值，凸包外结果为 NaN。"""
        values = np.asarray(values, dtype=np.float64)
        if values.ndim not in (1, 2) or len(values) != self._site_count or not np.isfinite(values).all():
            raise ValueError("Expected finite site values of shape (N,) or (N,K)")
        offsets, idx, weights = self.get_weights(queries)
        counts = np.diff(offsets)
        output = np.empty((len(counts),) + values.shape[1:], dtype=np.float64)
        output.fill(np.nan)
        valid = counts > 0
        if np.any(valid):
            w = weights if values.ndim == 1 else weights[:, None]
            output[valid] = np.add.reduceat(values[idx] * w, offsets[:-1][valid], axis=0)
        return output
