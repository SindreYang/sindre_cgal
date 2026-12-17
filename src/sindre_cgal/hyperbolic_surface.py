"""从有理坐标的对边粘合八边形构造闭合属二双曲曲面。"""
from fractions import Fraction
from operator import index
from typing import NamedTuple

import numpy as np


class Genus2HyperbolicTriangulation(NamedTuple):
    """六个局部图幅和九条成对粘合边，商空间中恰有一个顶点。"""

    lifted_faces: np.ndarray
    neighbor_faces: np.ndarray
    neighbor_sides: np.ndarray
    edge_ids: np.ndarray
    flips: int


def generate_genus2_hyperbolic_domain(seed):
    """从 CGAL 的固定 seed 工厂取得四个逆时针顶点，负坐标补余四个。

    输出为 (4,2) Fraction 数组，可直接用于 triangulate_genus2_hyperbolic_domain。
    不应先将数组转为浮点：舍入可能破坏基本域的精确面积约束。
    """
    from sindre_cgal import _hyperbolic_surface

    value = index(seed)
    if isinstance(seed, (bool, np.bool_)) or not 0 <= value <= 2**32 - 1:
        raise ValueError("Expected an integer seed in uint32 range")
    return np.array([Fraction(x) for x in _hyperbolic_surface.generate(value)], dtype=object).reshape(4, 2)


def _ratios(vertices, shape):
    limit = 10**78
    p = np.asarray(vertices, dtype=object)
    if p.shape != shape:
        raise ValueError(f"Expected exact hyperbolic coordinates with shape {shape}")
    ratios = []
    for value in p.flat:
        if isinstance(value, (bool, np.bool_, np.longdouble)) or not isinstance(
            value, (Fraction, int, np.integer, float, np.float16, np.float32, np.float64)
        ):
            raise ValueError("Expected exact Fraction, integer or finite float64 coordinates")
        if isinstance(value, np.integer):
            value = int(value)
        elif isinstance(value, np.floating):
            value = float(value)
        try:
            rational = Fraction(value)
        except (ValueError, OverflowError) as exc:
            raise ValueError("Expected finite octagon coordinates") from exc
        if max(abs(rational.numerator), rational.denominator) >= limit:
            raise ValueError("Coordinate ratio exceeds the 78-decimal-digit limit")
        ratios.append(str(rational))
    return ratios


def triangulate_genus2_hyperbolic_domain(vertices, *, centered=False):
    """精确剖分基本域 (p0,p1,p2,p3,-p0,-p1,-p2,-p3)，仅支持对边粘合。

    vertices 为 (4,2) 的整数、Fraction 或不超过 float64 的浮点值；所有输入
    都按其原值进行有理运算。须在 Poincaré 单位圆内、严格双曲凸、逆时针、
    精确面积为 4π；不投影浮点近似输入，也不接受锥点曲面。与 Bolza 上的多点
    Delaunay 不同，此接口计算可变度量曲面的单顶点剖分，不插入额外点。
    每个局部三角形 (6,3,2) 的坐标为近似浮点；第 s 条边从 s 指向
    (s+1)%3，邻面与邻边索引方向相反。九条边以 edge_ids 共享编号；
    跨缝图幅的同一条边不必重合。翻边超过 128 次则报错。
    """
    from sindre_cgal import _hyperbolic_surface

    lifted, adjacent, sides, edge_ids, flips = _hyperbolic_surface.triangulate(_ratios(vertices, (4, 2)), bool(centered))
    return Genus2HyperbolicTriangulation(lifted.reshape(6, 3, 2), adjacent, sides, edge_ids, flips)


def is_valid_genus2_hyperbolic_domain(vertices):
    """使用 CGAL 本地组合/图幅校验；违反精确基本域约束的输入报错。"""
    from sindre_cgal import _hyperbolic_surface
    return _hyperbolic_surface.domain_valid(_ratios(vertices, (4, 2)))


class HyperbolicIsometry2:
    """构造 Poincaré 圆盘原生等距变换，点映射和复合均保持精确有理数。"""

    __slots__ = ("_native",)

    def __init__(self, native=None):
        if native is None:
            from sindre_cgal import _hyperbolic_surface
            native = _hyperbolic_surface.Isometry()
        self._native = native

    @classmethod
    def translation(cls, point, *, inverse=False):
        """输入点移到原点，inverse=True 返回反向原生平移。"""
        from sindre_cgal import _hyperbolic_surface
        return cls(_hyperbolic_surface.Isometry.translation(_ratios(point, (2,)), bool(inverse)))

    @classmethod
    def rotation(cls, direction):
        """从圆盘内非零复数方向 a 构造绕原点乘 a/conjugate(a) 的旋转。"""
        from sindre_cgal import _hyperbolic_surface
        return cls(_hyperbolic_surface.Isometry.rotation(_ratios(direction, (2,))))

    def apply(self, point):
        """返回由两个 Fraction 组成的精确圆盘点。"""
        return tuple(Fraction(x) for x in self._native.apply(_ratios(point, (2,))))

    def compose(self, other):
        """原生复合；先施加 other，再施加当前变换。"""
        return type(self)(self._native.compose(other._native))
