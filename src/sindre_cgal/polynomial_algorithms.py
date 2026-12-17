"""CGAL 一元多项式的精确公因子和平方自由分解。"""
from fractions import Fraction

import numpy as np


def _coefficients(data):
    """按 NumPy 类型保存完整整数或二进制浮点系数。"""
    c = np.asarray(data)
    if c.ndim != 1 or not len(c):
        raise ValueError("Expected a nonempty one-dimensional coefficient array")
    if c.dtype.kind == "u" and c.dtype.itemsize <= 8:
        dtype = np.uint64
    elif c.dtype.kind == "i" and c.dtype.itemsize <= 8:
        dtype = np.int64
    elif c.dtype.kind == "f" and c.dtype.itemsize <= 8:
        dtype = np.float64
    else:
        raise ValueError("Expected NumPy integer or float64-compatible coefficients")
    return np.require(c, dtype=dtype, requirements=("C", "A"))


def _ratio(data):
    return Fraction(int(data[0], 16), int(data[1], 16))


def _exact_array(data):
    return np.fromiter((_ratio(value) for value in data), dtype=object, count=len(data))


def get_polynomial_gcd(left, right):
    """返回两个一元多项式的首一最大公因子；系数由常数项起排列。

    输入整数至 uint64/int64，浮点按已表示的精确二进制值计算。
    输出为一维 NumPy object 数组，元素是任意精度的 fractions.Fraction；
    不舍入有理结果。不在输入上施加容差，忽略末尾零且实际次数不超过 256。
    gcd(0,0) 约定为 [0]，单侧为零时将另一侧首一化。
    """
    from sindre_cgal import _polynomial_algorithms

    return _exact_array(_polynomial_algorithms.gcd(_coefficients(left),_coefficients(right)))


def get_polynomial_resultant(left, right):
    """返回两个一元多项式的精确结式，结果为 fractions.Fraction。

    输入和次数上限同 get_polynomial_gcd。非零多项式共根时结果为 0；
    单侧为零多项式时约定结果为 0，两侧为非零常数时结果为 1。
    """
    from sindre_cgal import _polynomial_algorithms

    return _ratio(_polynomial_algorithms.resultant(_coefficients(left), _coefficients(right)))


def square_free_decompose(coefficients):
    """返回 (leading, factors, multiplicities)，满足 leading * ∏ factors[i]**multiplicities[i]。

    factors 是按重数升序的一组首一、平方自由且彼此互素的多项式，
    不要求每个 factor 不可约，也不限制是否有实根。系数均为 Fraction，
    每个 factor 用从常数项起排列的一维 NumPy object 数组；重数为 int32。
    非零常数返回其值和空分量，零多项式不可分解。输入语义同 get_polynomial_gcd。
    """
    from sindre_cgal import _polynomial_algorithms

    leading, factors, ranks = _polynomial_algorithms.square_free(_coefficients(coefficients))
    return _ratio(leading), [_exact_array(f) for f in factors], np.asarray(ranks,dtype=np.int32)


def __getattr__(name):
    if name == "ExactPolynomial":
        from sindre_cgal.polynomial_modes import ExactPolynomial
        return ExactPolynomial
    raise AttributeError(name)
