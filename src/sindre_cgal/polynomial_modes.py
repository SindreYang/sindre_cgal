"""CGAL 1–3 元精确多项式与 1–2 元原生消元序列。"""
from operator import index

import numpy as np

from sindre_cgal import _polynomial_modes as _native
from sindre_cgal._exact_values import decoded
from sindre_cgal._exact_values import ratio
from sindre_cgal._exact_values import sparse_terms


def _order(axis, dimension):
    if isinstance(axis, (bool, np.bool_)):
        raise ValueError("Expected a polynomial variable index")
    a = index(axis)
    if a == -1:
        a = dimension - 1
    if not 0 <= a < dimension:
        raise ValueError("Variable index out of range")
    return a


def _axis_value(terms, dim):
    if not dim:
        return decoded(terms[0][1]) if terms else decoded(("0", "1"))
    return ExactPolynomial._from_native(terms, dim)


class ExactPolynomial:
    """精确 1–3 变量多项式。稠密系数各轴按幂递增，稀疏以幂元组作键。

    有理输出为 Fraction，变量从最内层开始编号。总次数最多 64。
    """
    __slots__ = ("_terms", "_dimension")

    def __init__(self, coefficients, *, dimension=None):
        if hasattr(coefficients, "items"):
            if dimension is None:
                first = next(iter(coefficients), None)
                if first is None:
                    raise ValueError("Specify a dimension for an empty sparse polynomial")
                dimension = len(first)
            dim = index(dimension)
            if not 1 <= dim <= 3 or len(coefficients) > 4096:
                raise ValueError("Unsupported polynomial dimensions or term count")
            packed = sparse_terms(coefficients, dim, 64)
        else:
            c = np.asarray(coefficients, dtype=object)
            dim = c.ndim
            if not 1 <= dim <= 3 or not c.size or c.size > 4096 or max(c.shape) > 65:
                raise ValueError("Expected bounded nonempty dense coefficients of one to three dimensions")
            if dimension is not None and index(dimension) != dim:
                raise ValueError("Dense coefficient rank does not match dimension")
            packed = [(powers, ratio(c[powers])) for powers in np.ndindex(c.shape) if c[powers] != 0]
        self._dimension = dim
        self._terms = _native.construct(dim, packed)

    @classmethod
    def _from_native(cls, terms, dimension):
        result = object.__new__(cls)
        result._dimension = dimension
        result._terms = list(terms)
        return result

    @property
    def dimension(self):
        return self._dimension

    def get_terms(self):
        """复制返回非零系数的稀疏字典。"""
        return {tuple(e): decoded(v) for e, v in self._terms}

    def get_coefficient(self, powers):
        """按完整幂元组读取系数。缺少的幂返回 Fraction(0)。"""
        return decoded(_native.coefficient(self.dimension, self._terms, [index(x) for x in powers]))

    def get_degree(self, axis=None):
        """返回总次数或指定变量次数；恒零多项式返回 -1。"""
        return _native.degree(self.dimension, self._terms, -1 if axis is None else _order(axis, self.dimension))

    def permute_variables(self, order):
        """重新命名变量。order 依次给出每个原变量的新轴号。"""
        return self._from_native(_native.permute(self.dimension, self._terms, [index(x) for x in order]), self.dimension)

    def evaluate(self, point, *, homogeneous=None):
        """精确求值。提供 homogeneous 时计算齐次化后的值，不作有理除法。"""
        q = [ratio(x) for x in point]
        if homogeneous is not None:
            q.append(ratio(homogeneous))
        return decoded(_native.evaluate(self.dimension, self._terms, q, homogeneous is not None))

    def substitute(self, values):
        """部分代入变量。保留原变量维度，已代入的变量指数变为 0。"""
        p = self._terms
        for axis, coordinate in values.items():
            p = _native.substitute(self.dimension, p, _order(axis, self.dimension), ratio(coordinate))
        return self._from_native(p, self.dimension)

    def transform(self, method, axis=-1, value=0):
        """变量平移、缩放、反转或幂位移，method 为 translate/scale/invert/shift。"""
        options = {"translate": 0, "scale": 1, "invert": 2, "shift": 3}
        if method not in options:
            raise ValueError("Unknown polynomial transform")
        if method == "shift":
            exponent, scalar = index(value), ratio(0)
        else:
            exponent, scalar = 0, ratio(value)
        return self._from_native(_native.transform(
            self.dimension, self._terms, _order(axis, self.dimension), options[method], scalar, exponent,
        ), self.dimension)

    def _same_dimension(self, other):
        if not isinstance(other, ExactPolynomial) or self.dimension != other.dimension:
            raise ValueError("Polynomials must have the same variables")

    def divide(self, divisor):
        """仅支持整除；不整除则报错，不丢弃余数。"""
        self._same_dimension(divisor)
        quot, _, _ = _native.divide(self.dimension, self._terms, divisor._terms, False)
        return self._from_native(quot, self.dimension)

    def pseudo_divide(self, divisor):
        """返回 (quotient, remainder, multiplier)，满足 multiplier*self=divisor*quotient+remainder。"""
        self._same_dimension(divisor)
        q, r, m = _native.divide(self.dimension, self._terms, divisor._terms, True)
        return self._from_native(q, self.dimension), self._from_native(r, self.dimension), _axis_value(m, self.dimension-1)

    def get_content(self, axis=-1):
        """以指定变量看作一元多项式，返回其系数公因子，允许非零常倍数。"""
        raw = _native.content(self.dimension, self._terms, _order(axis, self.dimension))
        return _axis_value(raw, self.dimension-1)

    def _serialize_sequence(self, data, mode):
        contents, left, right = data
        d = self.dimension - int(mode == "principal")
        values = [_axis_value(p, d) for p in contents]
        if mode == "cofactors":
            return values, [_axis_value(p, d) for p in left], [_axis_value(p, d) for p in right]
        return values

    def get_subresultants(self, other, *, axis=-1, mode="polynomials"):
        """CGAL 原生子结式、主系数或协因子序列。axis 移到最后，其他变量保持相对顺序。"""
        self._same_dimension(other)
        modes = {"polynomials": 0, "cofactors": 1, "principal": 2}
        if mode not in modes:
            raise ValueError("Unknown subresultant output mode")
        return self._serialize_sequence(_native.subresultants(
            self.dimension, self._terms, other._terms, _order(axis, self.dimension), modes[mode],
        ), mode)

    def get_sturm_habicht(self, *, axis=-1, mode="polynomials"):
        """CGAL 原生 Sturm–Habicht 普通/协因子/主系数序列，所选轴移到最后。"""
        modes = {"polynomials": 0, "cofactors": 1, "principal": 2}
        if mode not in modes:
            raise ValueError("Unknown Sturm–Habicht output mode")
        return self._serialize_sequence(_native.sturm(
            self.dimension, self._terms, _order(axis, self.dimension), modes[mode],
        ), mode)
