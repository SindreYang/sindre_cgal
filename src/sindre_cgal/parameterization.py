"""沿用三角网格坐标和索引的二维展平。"""
from sindre_cgal import _surface_uv  # type: ignore
from sindre_cgal._mesh_query import _query_mesh_arrays


def parameterize_disk(mesh, *, method="mean_value"):
    """返回原顶点顺序的 Nx2 UV，支持已切开的单个拓扑圆盘。

    method 可选 mean_value、tutte、authalic、conformal、lscm、arap。
    ARAP 使用 CGAL 自由边界的默认迭代，每个顶点沿用输入行号，
    以保持局部形状为优先，不保证能为所有曲面构造有效展平。
    局部翻转或退化面报错；ARAP 还拒绝自交 UV 边界。不自动生成切缝，不改原网格。
    """
    return _surface_uv.parameterize(*_query_mesh_arrays(mesh), method)
