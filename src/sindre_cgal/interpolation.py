"""二维散点自然邻域插值和多边形重心坐标。"""

import numpy as np

from ._interpolation_2 import NaturalNeighbor2

__all__ = [
    "NaturalNeighborInterpolator2D",
    "get_polygon_barycentric_coordinates",
    "get_polygon_barycentric_weights",
    "get_polygon_boundary_coordinates",
    "get_segment_barycentric_coordinates",
    "get_triangle_barycentric_coordinates",
    "HarmonicCoordinates2",
    "RegularNeighborInterpolator2D",
    "fit_sibson_gradient_2d",
    "get_surface_neighbor_coordinates",
    "get_surface_neighbor_indices",
]


def _neighbor_ids(indices):
    a = np.asarray(indices)
    if (a.ndim != 1 or (a.size and (a.dtype.kind not in "iu" or a.min() < 0
                                   or a.max() > np.iinfo(np.int32).max))):
        raise ValueError("Expected one-dimensional integer site indices")
    return np.asarray(a, dtype=np.int32, order="C")


def _neighbor_reduce(csr, values, count):
    values = np.asarray(values, dtype=np.float64)
    if values.ndim not in (1, 2) or len(values) != count or not np.isfinite(values).all():
        raise ValueError("Expected finite site values of shape (N,) or (N,K)")
    offsets, idx, weights = csr
    counts = np.diff(offsets)
    output = np.empty((len(counts),) + values.shape[1:], dtype=np.float64)
    output.fill(np.nan)
    valid = counts > 0
    if np.any(valid):
        w = weights if values.ndim == 1 else weights[:, None]
        output[valid] = np.add.reduceat(values[idx] * w, offsets[:-1][valid], axis=0)
    return output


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

    def get_leave_site_weights(self, indices):
        """查原站点排除自身后的原生自然邻居坐标，凸包站点返回空行。"""
        return self._native.get_leave_site_weights(_neighbor_ids(indices))

    def fit_gradients(self, values):
        """用排除自身的自然邻居拟合内部站点梯度，凸包站点为 NaN。"""
        values = np.asarray(values, dtype=np.float64, order="C")
        if values.shape != (self._site_count,):
            raise ValueError("Expected finite site values with shape (N,)")
        return self._native.fit_gradients(values)

    def interpolate(self, queries, values, *, method="linear", gradients=None):
        """自然邻域插值，凸包外结果为 NaN，不做外推。

        默认 linear 支持 (N,) 或 (N,K)。quadratic、sibson_c1、
        sibson_c1_square 和 farin_c1 需要标量值和对应 (N,2) 梯度。
        普通 Sibson 的根和组合按原生 Float64 算术求值；其它两种 C1
        使用精确坐标。Farin 不定义只有两个邻居的查询，返回 NaN。
        """
        c1 = {"sibson_c1": 0, "sibson_c1_square": 1, "farin_c1": 2}
        if not isinstance(method, str) or method not in ("linear", "quadratic", *c1):
            raise ValueError("Expected method linear, quadratic, sibson_c1, sibson_c1_square or farin_c1")
        if method == "linear":
            if gradients is not None:
                raise ValueError("gradients are only supported for non-linear interpolation")
            return _neighbor_reduce(self.get_weights(queries), values, self._site_count)
        values = np.asarray(values, dtype=np.float64)
        if values.shape != (self._site_count,) or not np.isfinite(values).all():
            raise ValueError("Nonlinear interpolation requires finite scalar site values of shape (N,)")
        if gradients is None:
            raise ValueError("Nonlinear interpolation requires site gradients of shape (N,2)")
        gradients = np.asarray(gradients, dtype=np.float64, order="C")
        if gradients.shape != (self._site_count, 2) or not np.isfinite(gradients).all():
            raise ValueError("Expected finite site gradients of shape (N,2)")
        q = np.asarray(queries, dtype=np.float64, order="C")
        if method == "quadratic":
            return self._native.quadratic(q, values[:, None], gradients)
        return self._native.c1(q, values[:, None], gradients, c1[method])


class RegularNeighborInterpolator2D:
    """复用原生二维加权正则剖分的邻域坐标和 Sibson 梯度。"""

    def __init__(self, sites, site_weights):
        from ._regular_neighbor_2 import RegularNeighbor2

        w = np.asarray(site_weights, dtype=np.float64, order="C")
        if w.ndim != 1:
            raise ValueError("Expected site_weights with shape (N,)")
        self._native = RegularNeighbor2(np.asarray(sites, dtype=np.float64, order="C"), w)
        self._site_count = len(w)

    def get_weights(self, queries, *, query_weights=None):
        """返回按查询行组织的正则邻居 CSR；查询权重默认零。"""
        q = np.asarray(queries, dtype=np.float64, order="C")
        if q.ndim != 2 or q.shape[1] != 2:
            raise ValueError("Expected finite query coordinates with shape (Q,2)")
        w = np.zeros(len(q)) if query_weights is None else np.asarray(query_weights, dtype=np.float64, order="C")
        if w.shape != (len(q),):
            raise ValueError("Expected query_weights with shape (Q,)")
        return self._native.get_weights(q, w)

    def get_leave_site_weights(self, indices):
        """按原站点索引排除自身；隐藏或凸包站点不返回邻居。"""
        return self._native.get_leave_site_weights(_neighbor_ids(indices))

    def fit_gradients(self, values):
        """按可见内部站点的原生正则邻居拟合，隐藏或外部站点为 NaN。"""
        v = np.asarray(values, dtype=np.float64, order="C")
        if v.shape != (self._site_count,):
            raise ValueError("Expected finite site values with shape (N,)")
        return self._native.fit_gradients(v)

    def interpolate(self, queries, values, *, query_weights=None):
        """正则邻域加权插值，查询没有有效功率邻域时返回 NaN。"""
        return _neighbor_reduce(self.get_weights(queries, query_weights=query_weights),
                                values, self._site_count)


def fit_sibson_gradient_2d(query, query_value, neighbors, weights, values):
    """用指定查询值和邻域权重拟合原生 Sibson 梯度，要求邻域满秩。"""
    from ._interpolation_2 import fit_gradient

    p = np.asarray(query, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64, order="C")
    v = np.asarray(values, dtype=np.float64, order="C")
    if p.shape != (2,) or w.ndim != 1 or v.ndim != 1:
        raise ValueError("Expected a 2D query and one-dimensional weights and values")
    return fit_gradient(p.reshape(1, 2), float(query_value),
                        np.asarray(neighbors, dtype=np.float64, order="C"), w, v)


def get_polygon_barycentric_coordinates(polygon, queries, *, method="mean_value", policy="precise",
                                        extrapolate=False):
    """返回 (Q,N) 广义重心权重，一列对应一个原多边形顶点。

    polygon 为 (N,2) 简单顶点环，不重复首点；顺逆时针均可。
    mean_value 支持凹多边形，wachspress 和 discrete_harmonic 要求严格凸。
    默认可算边界，域外查询整行 NaN。extrapolate=True 仅用于 mean_value，
    在没有命中边的无限支撑线时允许有符号的域外计算。
    默认 precise 使用 CGAL 的高精度二次复杂度分支；fast 使用线性复杂度
    分支，靠近边界时可能降低数值精度。precise_unchecked 或
    fast_unchecked 选择原生不检查边界的计算分支，显式拒绝边界查询。
    """
    from ._polygon_barycentric_2 import weights

    P = np.asarray(polygon, dtype=np.float64, order="C")
    Q = np.asarray(queries, dtype=np.float64, order="C")
    return weights(P, Q, method, policy, bool(extrapolate))


def get_polygon_barycentric_weights(polygon, queries, *, method="mean_value"):
    """返回原生未归一化的快速权重，严格限于多边形内部。"""
    from ._polygon_barycentric_2 import weights

    return weights(np.asarray(polygon, dtype=np.float64, order="C"),
                   np.asarray(queries, dtype=np.float64, order="C"),
                   method, "fast_unchecked", False, True)


def get_segment_barycentric_coordinates(segment, queries):
    """返回一条非退化 (2,2) 线段的重心坐标，支持同一直线的有符号外推。"""
    from ._polygon_barycentric_2 import simplex

    return simplex(np.asarray(segment, dtype=np.float64, order="C"),
                   np.asarray(queries, dtype=np.float64, order="C"), 1)


def get_triangle_barycentric_coordinates(triangle, queries):
    """返回非退化 (3,2) 三角形的批量重心坐标，允许域外有符号结果。"""
    from ._polygon_barycentric_2 import simplex

    return simplex(np.asarray(triangle, dtype=np.float64, order="C"),
                   np.asarray(queries, dtype=np.float64, order="C"), 2)


def get_polygon_boundary_coordinates(polygon, queries):
    """返回 (边界命中布尔表, 权重)，非边界位置权重整行 NaN。"""
    from ._polygon_barycentric_2 import boundary

    hit, values = boundary(np.asarray(polygon, dtype=np.float64, order="C"),
                           np.asarray(queries, dtype=np.float64, order="C"))
    return hit.astype(bool), values


class HarmonicCoordinates2:
    """在可复用原生受限 Delaunay 域中计算有限元调和坐标。

    与闭式 discrete_harmonic 不同，本类使用细化域顶点的稀疏线性系统。
    max_edge_length 为输入同单位的正长度，细化越小耗时和内存越大。
    为限制资源，范围与细化比不得大于 512，最多 20 万域节点和
    2 千万坐标系数。过粗且无内点时仍可读取网格，但无法求解 FEM。
    """

    def __init__(self, polygon, *, max_edge_length):
        from ._harmonic_coordinates_2 import HarmonicCoordinates2 as Native

        self._state = Native(np.asarray(polygon, dtype=np.float64, order="C"), float(max_edge_length))

    def get_delaunay_domain(self):
        """返回 (节点坐标, 三角形索引, 边界节点布尔表)，索引为原生域编号。"""
        v, f, boundary = self._state.get_delaunay_domain()
        return v, f, boundary.astype(bool)

    def get_weights(self, queries):
        """按查询位置返回 (Q,N) 权重；区域外整行 NaN。"""
        return self._state.get_weights(np.asarray(queries, dtype=np.float64, order="C"))

    def get_node_weights(self, indices):
        """按当前离散域的节点编号读取权重，列按原始多边形顶点排序。"""
        ids = np.asarray(indices)
        if (ids.ndim != 1 or (ids.size and (ids.dtype.kind not in "iu" or ids.min() < 0
                                         or ids.max() > np.iinfo(np.int32).max))):
            raise ValueError("Expected a one-dimensional array of int32 domain node indices")
        return self._state.get_node_weights(np.asarray(ids, dtype=np.int32, order="C"))

    def get_all_node_weights(self):
        """按当前网格节点顺序一次返回全部原生 FEM 权重。"""
        return self._state.get_all_node_weights()


def _surface_neighbors(samples, queries, normals, *, coordinates, return_certificate, radius):
    """共享原样本格式；只有请求证书才走额外的截面判断。"""
    from ._surface_neighbors_3 import surface_neighbors

    args = [np.asarray(rows, dtype=np.float64, order="C") for rows in (samples, queries, normals)]
    if not return_certificate:
        if radius is not None:
            raise ValueError("radius requires return_certificate=True")
        result = surface_neighbors(*args, coordinates)
        return result if coordinates else result[:2]

    from ._surface_neighbors_3 import surface_neighbors_certified

    limits = np.empty(0, dtype=np.float64)
    if radius is not None:
        raw = np.asarray(radius)
        if raw.dtype.kind not in "iuf" or raw.ndim > 1 or not np.isfinite(raw).all() or np.any(raw < 0):
            raise ValueError("Expected a finite non-negative radius or one per query")
        if args[1].ndim != 2 or (raw.ndim == 1 and raw.shape != (len(args[1]),)):
            raise ValueError("Expected one search radius per query")
        limits = (
            np.full(len(args[1]), float(raw), dtype=np.float64)
            if raw.ndim == 0 else np.asarray(raw, dtype=np.float64, order="C")
        )
    offsets, indices, weights, certified = surface_neighbors_certified(*args, coordinates, limits)
    flags = certified.astype(bool, copy=False)
    return (offsets, indices, weights, flags) if coordinates else (offsets, indices, flags)


def get_surface_neighbor_coordinates(samples, queries, normals, *, return_certificate=False, radius=None):
    """返回曲面切平面 Voronoi 邻域的 CSR 偏移、源行及归一化坐标。

    samples 为 (N,3)，queries/normals 为 (Q,3)，法向非零。低维或
    无界截面为空行，查询恰好等于样本时仍返回该样本；同一投影不同高度
    的查询与站点歧义会报错。
    return_certificate=True 时另返回 (Q,) 布尔值。自动半径为查询到
    最远已知样本的三维距离，也可指定原坐标单位的 radius（标量或 Q 个）。
    显式半径须包含全部输入样本；调用方保证球内样本未漏。仅当有界截面的
    所有 Voronoi 顶点距查询严格小于半径的一半，才认证球外新样本不会改变
    查询的截面或面积坐标。等号、无界截面和低维输入不认证。这不是
    对法向准确性或整个曲面重建质量的判定。
    """
    return _surface_neighbors(
        samples, queries, normals, coordinates=True, return_certificate=return_certificate, radius=radius,
    )


def get_surface_neighbor_indices(samples, queries, normals, *, return_certificate=False, radius=None):
    """只返回曲面切平面正则剖分一环邻居的 CSR 偏移和原样本行。

    不计算 Voronoi 面积坐标。输入及可选范围证书同
    get_surface_neighbor_coordinates；低维或无界时不认证，即使是同址样本。
    """
    return _surface_neighbors(
        samples, queries, normals, coordinates=False, return_certificate=return_certificate, radius=radius,
    )
