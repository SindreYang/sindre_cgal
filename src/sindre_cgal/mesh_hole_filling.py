"""CGAL 定向三角网格边界查询和单孔补片。"""

import math
from numbers import Integral
from numbers import Real
from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray

from ._mesh_query import _query_mesh_arrays


class HoleFillResult(NamedTuple):
    """补孔后的网格及追加的面、顶点行号。"""

    vertices: NDArray[np.float64]
    faces: NDArray[np.int32]
    patch_face_indices: NDArray[np.int32]
    patch_vertex_indices: NDArray[np.int32]


class FairedHoleFillResult(NamedTuple):
    """选定孔的补片和独立平滑状态：True、False 或无新增顶点时 None。"""

    patch: HoleFillResult
    fairing_succeeded: bool | None


def get_mesh_boundary_loops(mesh):
    """返回有向流形三角网格的边界环，每个环为原始 int32 顶点行号。

    沿原生边界方向，最小行号在首位，不重复闭合点；封闭网格返回空列表。
    这是拓扑查询，并不表示某个环可被补成无相交曲面。
    """
    from ._mesh_hole_filling import loops

    v, f = _query_mesh_arrays(mesh)
    return [np.asarray(loop, dtype=np.int32) for loop in loops(v, f)]


def fill_mesh_hole(mesh, boundary, *, refine=False, density=math.sqrt(2.0),
                   prefer_planar=True, allow_cubic=False, threshold_distance=None,
                   use_delaunay=True):
    """以 CGAL 原生方法补一个完整边界环，返回新网格和补片行号。

    boundary 是按环走向排列的原始顶点行号；接受轮换、反向及尾端重复首点。
    仅填选定环；原始顶点坐标及原始面行号、索引、绕序完全保留。
    默认仅三角化、不增顶点；refine=True 可在补片内部按 density 细化，
    density 范围 [1,4]，值大更密。prefer_planar 优先尝试拟合平面的 2D
    Delaunay。use_delaunay 控制是否尝试 3D Delaunay，默认开启。
    至少开启一种搜索；关闭 3D 不会自动启用立方搜索。
    threshold_distance 可指定边界点到拟合平面的最大距离（输入坐标单位，
    有限且非负），超出则跳过 2D；None 使用 CGAL 默认值。仅用于 prefer_planar=True。
    默认不走立方复杂度搜索；可显式开启，环最多 256 点。

    要求原始网格有向、流形、无退化面或自相交。补片必须恰好沿该环缝合，
    形成连通拓扑圆盘，且不触碰其它边界或造成自相交；失败将报错，不返回
    部分结果。不会平滑、翻转原始面或把整个网格隐式封闭。
    """
    result, _ = _fill_mesh_hole(mesh, boundary, refine, density, prefer_planar,
                                allow_cubic, threshold_distance, use_delaunay, -1)
    return result


def fill_and_fair_mesh_hole(mesh, boundary, *, density=math.sqrt(2.0),
                            prefer_planar=True, allow_cubic=False, threshold_distance=None,
                            use_delaunay=True, fairing_continuity=1):
    """补指定孔并细化，仅平滑细化新增的内部顶点，原始网格和缝边不变。

    fairing_continuity 为 0、1 或 2，默认 1。未新增顶点时状态为 None；
    求解失败时保留已细化补片并返回 False。补洞失败或结果未通过几何验证仍报错。
    其它参数与 fill_mesh_hole 一致。
    """
    if isinstance(fairing_continuity, (bool, np.bool_)) or not isinstance(fairing_continuity, Integral):
        raise TypeError("fairing_continuity must be an integer")
    if fairing_continuity not in (0, 1, 2):
        raise ValueError("fairing_continuity must be 0, 1 or 2")
    result, status = _fill_mesh_hole(mesh, boundary, True, density, prefer_planar,
                                    allow_cubic, threshold_distance, use_delaunay,
                                    int(fairing_continuity))
    return FairedHoleFillResult(result, None if status < 0 else bool(status))


def _fill_mesh_hole(mesh, boundary, refine, density, prefer_planar, allow_cubic,
                    threshold_distance, use_delaunay, fairing_continuity):
    from ._mesh_hole_filling import fill

    for value in (refine, prefer_planar, allow_cubic, use_delaunay):
        if not isinstance(value, (bool, np.bool_)):
            raise TypeError("refine, prefer_planar, allow_cubic and use_delaunay must be booleans")
    if not (prefer_planar or use_delaunay or allow_cubic):
        raise ValueError("At least one hole triangulation search must be enabled")
    if threshold_distance is not None:
        if isinstance(threshold_distance, (bool, np.bool_)) or not isinstance(threshold_distance, Real):
            raise TypeError("threshold_distance must be a real number or None")
        threshold_distance = float(threshold_distance)
        if not math.isfinite(threshold_distance) or threshold_distance < 0:
            raise ValueError("threshold_distance must be finite and non-negative")
        if not prefer_planar:
            raise ValueError("threshold_distance requires prefer_planar=True")
    vertices, faces = _query_mesh_arrays(mesh)
    loop = np.asarray(boundary)
    if loop.ndim != 1 or loop.dtype.kind not in "iu" or loop.size < 3:
        raise ValueError("Expected an ordered one-dimensional integer boundary loop")
    if int(loop.min()) < 0 or int(loop.max()) >= len(vertices) or int(loop.max()) > np.iinfo(np.int32).max:
        raise ValueError("Boundary index out of range")
    result = fill(vertices, faces, np.asarray(loop, dtype=np.int32, order="C"),
                  bool(refine), float(density), bool(prefer_planar), bool(allow_cubic),
                  -1.0 if threshold_distance is None else threshold_distance, bool(use_delaunay),
                  fairing_continuity)
    return HoleFillResult(*result[:4]), result[4]


def triangulate_hole_polyline(points, *, prefer_planar=True, allow_cubic=False, third_points=None):
    """从一条有序三维闭合边界生成三角补片，返回原点行号（int32）。

    points 为实数 (N,3) 坐标，顺序给出闭合环，末尾可重复首点一次。
    返回 (N-2,3) 面索引（N 不含重复端点），不增加点、不修改输入；
    补片沿边的面绕序与输入环方向一致。没有承载网格，不能检测补片
    与环外几何的碰撞，也不支持多环或细化。
    third_points 可按顺序为每条有向边提供环外邻面的第三点，包括最后一边。
    行数等于不同边界点数，边界末尾重复首点时不要重复第三点。
    引导模式要求 prefer_planar=False，避免平面 CDT 忽略引导点。

    最多 1024 个不同边界点；相交、重叠、重复或全共线边界抛 ValueError。
    默认先尝试近似平面的 2D CDT，失败再尝试原生 3D Delaunay。
    allow_cubic=True 允许原生立方复杂度回退，此时最多 256 个边界点。
    即使输入环合法，算法找不到有效无自交盘状补片也会抛 RuntimeError，
    不返回空结果或部分面。
    """
    from ._mesh_hole_filling import triangulate_polyline

    if not all(isinstance(value, (bool, np.bool_)) for value in (prefer_planar, allow_cubic)):
        raise TypeError("prefer_planar and allow_cubic must be booleans")
    vertices = np.asarray(points)
    if vertices.ndim != 2 or vertices.shape[1] != 3 or vertices.dtype.kind not in "iuf":
        raise ValueError("Expected an ordered finite real (N,3) boundary")
    if third_points is not None:
        if prefer_planar:
            raise ValueError("third_points requires prefer_planar=False")
        guide = np.asarray(third_points)
        if guide.ndim != 2 or guide.shape[1] != 3 or guide.dtype.kind not in "iuf":
            raise ValueError("Expected finite real (N,3) third_points")
        from ._mesh_hole_filling import triangulate_polyline_guided

        return triangulate_polyline_guided(
            np.asarray(vertices, dtype=np.float64, order="C"),
            np.asarray(guide, dtype=np.float64, order="C"),
            bool(allow_cubic),
        )
    return triangulate_polyline(
        np.asarray(vertices, dtype=np.float64, order="C"),
        bool(prefer_planar),
        bool(allow_cubic),
    )
