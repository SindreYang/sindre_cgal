"""CGAL 热法的独立源估计及显式原生求解器。"""

from operator import index

import numpy as np

from ._mesh_query import _query_mesh_arrays


def get_intrinsic_heat_geodesic_distances(mesh, sources):
    """以 CGAL 内蕴 Delaunay 热法逐源求距离，再取逐顶点最小值。

    接受单一连通的定向流形三角面（可有边界）及原始顶点整数行号；
    返回 (N,) float64 距离，源点严格为零，输入顶点、三角面不修改。
    内蕴 Delaunay 翻边只用于求解，不返回改动网格。非源距离是数值近似，
    不保证精确测地线或严格下界。退化或无法可靠表示的输出会报错。

    多源时复用一次分解，但逐源独立求解。不调用 CGAL 联合多源势值折叠。
    唯一源点数量乘顶点数最多 3,000 万；超限用现有默认热法或缩小输入。
    本接口不改变 geodesics 模块既有默认求解器。
    """
    from ._intrinsic_heat_geodesics import estimate

    vertices, faces = _query_mesh_arrays(mesh)
    rows = np.asarray(sources)
    if rows.ndim == 0:
        rows = rows.reshape(1)
    if rows.ndim != 1 or rows.dtype.kind not in "iu" or not rows.size:
        raise ValueError("Expected one or more integer source vertex indices")
    if int(rows.min()) < 0 or int(rows.max()) >= len(vertices) or int(rows.max()) > np.iinfo(np.int32).max:
        raise ValueError("Source vertex index out of range")
    return estimate(vertices,faces,np.asarray(rows,dtype=np.int32,order="C"))

def _source_rows(sources, n):
    """逐项读取整数，保留布尔和超长整数以便转换前拒绝。"""
    rows = np.asarray(sources, dtype=object)
    if rows.ndim == 0:
        rows = rows.reshape(1)
    if rows.ndim != 1:
        raise ValueError("Expected a sequence of integer source vertex indices")
    ids = np.empty(rows.shape, dtype=np.int32)
    limit = np.iinfo(np.int32).max
    for i, item in enumerate(rows):
        try:
            if isinstance(item, (bool, np.bool_)):
                raise TypeError
            vertex = index(item)
        except TypeError:
            raise ValueError("Expected integer source vertex indices") from None
        if not 0 <= vertex < n or vertex > limit:
            raise ValueError("Source vertex index out of range")
        ids[i] = vertex
    return ids


class NativeHeatGeodesicSolver:
    """复用 CGAL 原生热法预处理和分解；原默认 HeatGeodesicSolver 不变。

    method 为 direct（原三角剖分，无翻边）或 intrinsic_delaunay（内蕴
    三角剖分）。仅后者可用 mollify_degenerate_faces=True 接受局部
    有严格正边长的共线三角面；同位置、全退化和退化拓扑仍拒绝。
    """

    def __init__(self, mesh, *, method="intrinsic_delaunay", mollify_degenerate_faces=False):
        from ._intrinsic_heat_geodesics import _NativeHeatGeodesicSolver

        if method not in ("direct", "intrinsic_delaunay"):
            raise ValueError("Expected direct or intrinsic_delaunay heat method")
        if not isinstance(mollify_degenerate_faces, (bool, np.bool_)):
            raise TypeError("mollify_degenerate_faces must be a boolean")
        intrinsic = method == "intrinsic_delaunay"
        if not intrinsic and mollify_degenerate_faces:
            raise ValueError("Only intrinsic_delaunay supports mollification")
        vertices, faces = _query_mesh_arrays(mesh)
        self._n = len(vertices)
        self._solver = _NativeHeatGeodesicSolver(vertices, faces, intrinsic, bool(mollify_degenerate_faces))

    def set_sources(self, sources):
        """设置整组源点，空序列清除。"""
        self._solver.set_sources(_source_rows(sources, self._n))

    def add_sources(self, sources):
        """添加源顶点；重复项不改变源集。"""
        self._solver.add_sources(_source_rows(sources, self._n))

    def remove_sources(self, sources):
        """删除指定源顶点；不存在的源保持不变。"""
        self._solver.remove_sources(_source_rows(sources, self._n))

    def get_sources(self):
        """返回排序后的源顶点行号。"""
        return self._solver.get_sources()

    def get_distances(self, *, joint=False):
        """返回逐顶点原生估计；联合多源必须明确设 joint=True。

        联合结果是 CGAL 原生势值折叠，不是逐源距离的最小值；非源
        可等于零。需要独立源最小时，使用 get_intrinsic_heat_geodesic_distances。
        """
        if not isinstance(joint, (bool, np.bool_)):
            raise TypeError("joint must be a boolean")
        return self._solver.get_distances(bool(joint))


def get_direct_heat_geodesic_distances(mesh, sources, *, joint=False):
    """在原三角剖分上使用 CGAL Direct 热法；联合多源需 joint=True。"""
    solver = NativeHeatGeodesicSolver(mesh, method="direct")
    solver.set_sources(sources)
    return solver.get_distances(joint=joint)
