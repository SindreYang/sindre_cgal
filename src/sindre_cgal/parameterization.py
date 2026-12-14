"""沿用三角网格坐标和索引的二维展平。"""
from math import isfinite

from sindre_cgal import _surface_uv  # type: ignore
from sindre_cgal._mesh_query import _query_mesh_arrays


def parameterize_disk(mesh, *, method="mean_value", arap_lambda=None):
    """返回原顶点顺序的 Nx2 UV，支持已切开的单个拓扑圆盘。

    method 可选 mean_value、tutte、authalic、conformal、lscm、arap。
    ARAP 使用 CGAL 自由边界的默认迭代，每个顶点沿用输入行号，
    以保持局部形状为优先，不保证能为所有曲面构造有效展平。
    arap_lambda 仅用于 arap，是 CGAL 的角度与形状权衡：0 偏向保角，
    增大时更强调局部形状；None 保持上游默认 1000。显式值须非负且有限。
    局部翻转或退化面报错；ARAP 还拒绝自交 UV 边界。不自动生成切缝，不改原网格。
    """
    if arap_lambda is None:
        return _surface_uv.parameterize(*_query_mesh_arrays(mesh), method)
    if method != "arap":
        raise ValueError("arap_lambda is only available for the arap method")
    arap_lambda = float(arap_lambda)
    if not isfinite(arap_lambda) or arap_lambda < 0:
        raise ValueError("arap_lambda must be finite and non-negative")
    return _surface_uv.parameterize(*_query_mesh_arrays(mesh), method, arap_lambda)
