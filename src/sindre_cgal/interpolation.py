"""二维散点自然邻域插值和多边形重心坐标。"""

import numpy as np

from ._interpolation_2 import NaturalNeighbor2

__all__ = ["NaturalNeighborInterpolator2D", "get_polygon_barycentric_coordinates"]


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

    def interpolate(self, queries, values, *, method="linear", gradients=None):
        """自然邻域插值，凸包外结果为 NaN，不做外推。

        默认 linear 支持 (N,) 标量或 (N,K) 多通道值。
        quadratic 调用 CGAL 二次插值，仅支持 (N,) 标量及同序 (N,2)
        梯度 [df/dx, df/dy]。给定准确梯度可复现二次多项式，但不保证 C1 连续。
        """
        if not isinstance(method, str) or method not in ("linear", "quadratic"):
            raise ValueError("Expected method 'linear' or 'quadratic'")
        values = np.asarray(values, dtype=np.float64)
        if method == "quadratic":
            if values.shape != (self._site_count,) or not np.isfinite(values).all():
                raise ValueError("Quadratic interpolation requires finite scalar site values of shape (N,)")
            if gradients is None:
                raise ValueError("Quadratic interpolation requires site gradients of shape (N,2)")
            gradients = np.asarray(gradients, dtype=np.float64, order="C")
            if gradients.shape != (self._site_count, 2) or not np.isfinite(gradients).all():
                raise ValueError("Expected finite site gradients of shape (N,2)")
            Q = np.asarray(queries, dtype=np.float64, order="C")
            return self._native.quadratic(Q, values[:, None], gradients)
        if gradients is not None:
            raise ValueError("gradients are only supported for quadratic interpolation")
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


def get_polygon_barycentric_coordinates(polygon, queries, *, method="mean_value", policy="precise"):
    """返回 (Q,N) 广义重心权重，一列对应一个原多边形顶点。

    polygon 为 (N,2) 简单顶点环，不重复首点；顺逆时针均可。
    mean_value 支持凹多边形，wachspress 和 discrete_harmonic 要求严格凸。
    边界点可计算，域外查询整行 NaN；不做外推。权重为 float64。
    默认 precise 使用 CGAL 的高精度二次复杂度分支；fast 使用线性复杂度
    分支，靠近边界时可能降低数值精度。两者都处理精确的边界点和顶点。
    """
    from ._polygon_barycentric_2 import weights

    P = np.asarray(polygon, dtype=np.float64, order="C")
    Q = np.asarray(queries, dtype=np.float64, order="C")
    return weights(P, Q, method, policy)
