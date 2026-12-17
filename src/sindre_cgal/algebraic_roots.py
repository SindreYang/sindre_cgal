"""CGAL 一元多项式的精确实根隔离。"""

import numpy as np


def get_real_root_intervals(coefficients):
    """返回按实根严格升序排列的 (bounds, multiplicities)。

    coefficients 为有限的一维整数或实浮点系数，按常数项到最高次项排列；
    转为 float64 后按其精确二进制有理数解释。不接受复数 dtype，即使
    虚部为零。忽略末尾零系数，实际次数最多 256。
    非零常数返回空数组；零多项式有无限多根，抛 ValueError。

    bounds 为 (K,2) float64 保守闭区间；可精确表示的根对应单点，
    否则采用夹住根的两相邻可表示值。根超出 float64 范围时使用一侧
    无穷端点。不同精确根的浮点包围区间可能相接甚至相同，但不会合并。
    multiplicities 为 (K,) int32 重数，同一区间值的行不等于同一个根。
    """
    from sindre_cgal import _algebraic_roots

    raw = np.asarray(coefficients)
    if raw.ndim != 1:
        raise ValueError("Expected one-dimensional polynomial coefficients")
    if raw.dtype.kind not in "iuf":
        raise ValueError("Expected real numeric polynomial coefficients")
    c = np.require(raw, dtype=np.float64, requirements=("C", "A"))
    return _algebraic_roots.isolate(c)


class AlgebraicRoot:
    """持久化精确实根对象；近似接口返回有理闭区间，从不以浮点中点做判号。"""

    __slots__ = ("_handle",)

    def __init__(self, handle):
        self._handle = handle

    @classmethod
    def from_index(cls, coefficients, root_index):
        """按从小到大的不重复实根排序构造；索引从 0 开始。"""
        from operator import index

        from sindre_cgal import _algebraic_root_state as native
        from sindre_cgal._exact_values import exact_vector
        return cls(native.Root.from_index(exact_vector(coefficients), index(root_index)))

    @classmethod
    def from_interval(cls, coefficients, lower, upper):
        """从严格隔离开区间构造。端点不得为根，重根只算一个。"""
        from sindre_cgal import _algebraic_root_state as native
        from sindre_cgal._exact_values import exact_vector
        from sindre_cgal._exact_values import ratio
        return cls(native.Root.from_interval(exact_vector(coefficients), ratio(lower), ratio(upper)))

    def compare(self, other):
        """按精确根顺序返回 -1、0 或 +1，包括由不同多项式定义的同一个根。"""
        return self._handle.compare(other._handle)

    def get_approximation(self, bits=53, *, relative=False):
        """用绝对或相对二进制精度精确约束根，返回 (Fraction, Fraction)。"""
        from operator import index

        from sindre_cgal._exact_values import decoded
        return tuple(decoded(x) for x in self._handle.approximate(index(bits), bool(relative)))

    def isolate_against(self, coefficients):
        """隔离当前根且排除另一个非零多项式中所有不同的实根。"""
        from sindre_cgal._exact_values import decoded
        from sindre_cgal._exact_values import exact_vector
        return tuple(decoded(x) for x in self._handle.isolate_against(exact_vector(coefficients)))

    def get_rational_between(self, larger):
        """返回两个严格升序代数根之间的一个精确有理数。"""
        from sindre_cgal._exact_values import decoded
        return decoded(self._handle.between(larger._handle))

    def get_polynomial(self):
        """取 CGAL 原生定义多项式的精确系数，按常数项向上排列。"""
        from sindre_cgal._exact_values import decoded
        return tuple(decoded(x) for x in self._handle.polynomial())

    def sign_at(self, coefficients):
        """精确判断指定一元多项式在当前根上的符号。"""
        from sindre_cgal._exact_values import exact_vector
        return self._handle.sign_at(exact_vector(coefficients))

    def is_zero_at(self, coefficients):
        """判定当前代数根是否也是给定多项式的根。"""
        from sindre_cgal._exact_values import exact_vector
        return self._handle.is_zero_at(exact_vector(coefficients))


def get_real_root_count(coefficients):
    """使用原生计数器返回不同的实根数。零多项式报错。"""
    from sindre_cgal import _algebraic_root_state as native
    from sindre_cgal._exact_values import exact_vector
    return native.count(exact_vector(coefficients))


class AlgebraicPoint2:
    """CGAL 的实二元代数点，不将代数值降级成 float64。"""

    __slots__ = ("_handle",)

    def __init__(self, handle):
        self._handle = handle

    @classmethod
    def from_coordinates(cls, x, y):
        """将两个独立精确代数实根合成为一个原生代数点。"""
        from sindre_cgal import _algebraic_root_state as native
        return cls(native.Point2.from_roots(x._handle, y._handle))

    def get_coordinate(self, axis):
        """返回 x 或 y 的精确代数实根，可以独立求隔离区间或判号。"""
        from operator import index
        return AlgebraicRoot(self._handle.coordinate(index(axis)))

    def get_coordinate_polynomial(self, axis):
        """返回指定坐标在 CGAL 表示中的平方自由定义多项式。"""
        from operator import index

        from sindre_cgal._exact_values import decoded
        return tuple(decoded(v) for v in self._handle.coordinate_polynomial(index(axis)))

    def get_approximation(self, bits=53):
        """绝对二进制精度的 x 和 y 两个有理保守区间。"""
        from operator import index

        from sindre_cgal._exact_values import decoded
        return tuple(tuple(decoded(x) for x in axis) for axis in self._handle.approximate(index(bits)))

    def compare(self, other):
        """按原生字典序精确排序，返回 -1、0 或 +1。"""
        return self._handle.compare(other._handle)

    def sign_at(self, coefficients):
        """精确判断 {(x次数,y次数):系数} 多项式在本点的符号。"""
        from sindre_cgal._exact_values import sparse_terms
        return self._handle.sign_at(sparse_terms(coefficients, 2, 12))

    def is_zero_at(self, coefficients):
        """在本代数点验证二元多项式为零。"""
        from sindre_cgal._exact_values import sparse_terms
        return self._handle.is_zero_at(sparse_terms(coefficients, 2, 12))


def solve_algebraic_points(first, second):
    """原生求解二元有限交点，返回 (AlgebraicPoint2, 原生重数) 的列表。

    输入均为 {(x次数,y次数):系数}，总次数最多 12；拒绝含公共因子或全零
    方程的系统，非零常数方程直接表示无解。不支持一般多变量根求解。
    """
    from sindre_cgal import _algebraic_root_state as native
    from sindre_cgal._exact_values import sparse_terms
    return [(AlgebraicPoint2(p), m) for p, m in native.solve_2(
        sparse_terms(first, 2, 12), sparse_terms(second, 2, 12)
    )]
