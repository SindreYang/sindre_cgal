"""从已知曲面微分场提取脊线。"""

from enum import IntEnum

import numpy as np

from sindre_cgal._mesh_query import _query_mesh_arrays


class RidgeType(IntEnum):
    """CGAL 原生曲线类型，与返回的类型数组值对应。"""

    MAX_ELLIPTIC = 1
    MAX_HYPERBOLIC = 2
    MAX_CREST = 3
    MIN_ELLIPTIC = 4
    MIN_HYPERBOLIC = 5
    MIN_CREST = 6


def get_surface_ridges(
    mesh, curvatures, extremalities, maximal_directions, minimal_directions,
    *, kind="max", ridge_tests=None,
):
    """在带边界或封闭的有向流形三角网格上追踪 CGAL 脊线。

    逐顶点输入主曲率 (k1,k2)（降序、有符号、长度的倒数）、
    主方向导数 (b0,b3)（长度平方的倒数）和两组正交单位主方向。
    行号与网格顶点一致；两主方向的叉积应与网格定向一致，
    改变方向符号时应同时更新对应导数的符号。
    不重新估计曲率和法向。kind 可选 "max"、"min" 和 "crest"。
    默认使用三阶判别；可通过 ridge_tests 的逐顶点四阶判别量 (P1,P2)
    使用四阶判别。对三/四阶 Monge 系数，分别为
    3*b1²+(k1-k2)*(c0-3*k1³) 和 3*b2²+(k2-k1)*(c4-3*k2³)。

    返回 (points, offsets, types, metrics, edges, weights)：
    每条曲线占 points[offsets[i]:offsets[i+1]]，且有对应 RidgeType；
    metrics[i] 为 CGAL 的（强度，锐度），三阶时锐度无定义、固定填 0。
    edges 为每个交点的原始有向顶点索引，weights 是起点的重心权重。
    无曲线时 offsets=[0]，其它数组为空。网格未被修改，边界不补齐；
    方向场或精度导致不明确的穿边会报错。重复起终点保留 CGAL 的原样。
    """
    from sindre_cgal import _surface_ridges

    choices = {"max": 0, "min": 1, "crest": 2}
    if not isinstance(kind, str) or kind not in choices:
        raise ValueError("Expected ridge kind max, min or crest")
    vertices, faces = _query_mesh_arrays(mesh)
    fields = [curvatures, extremalities, maximal_directions, minimal_directions]
    fields = [np.asarray(field, dtype=np.float64, order="C") for field in fields]
    tests = (np.empty((0, 2)) if ridge_tests is None
             else np.asarray(ridge_tests, dtype=np.float64, order="C"))
    return _surface_ridges.extract(vertices, faces, *fields, tests, choices[kind], ridge_tests is not None)


class UmbilicType(IntEnum):
    """CGAL 原生脐点分类。"""

    NON_GENERIC = 0
    ELLIPTIC = 1
    HYPERBOLIC = 2


def get_surface_umbilics(mesh, curvatures, maximal_directions, minimal_directions, *, patch_size=2.0):
    """返回 (vertex_ids, points, types, offsets, edges) 的原生脐点结果。

    三角网格及输入主曲率与方向的合同同 get_surface_ridges。
    patch_size 为局部一环尺度倍数（1 至 64）；开放边界及接触边界、
    不能形成简单局部闭环的候选不分类。edges 采用原始有向端点号；
    第 i 个脐点的闭环是 edges[offsets[i]:offsets[i+1]]。
    """
    from sindre_cgal import _surface_ridges

    vertices,faces=_query_mesh_arrays(mesh)
    return _surface_ridges.extract_umbilics(
        vertices,faces,np.asarray(curvatures,dtype=np.float64,order="C"),
        np.asarray(maximal_directions,dtype=np.float64,order="C"),
        np.asarray(minimal_directions,dtype=np.float64,order="C"),float(patch_size),
    )
