"""限制原生精确输入资源，同时避免将整数或 Fraction 窄化为浮点。"""
from fractions import Fraction
from operator import index

import numpy as np


def ratio(value):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError("Expected an exact real coefficient, not a boolean")
    try:
        if isinstance(value, (float, np.floating)):
            if not np.isfinite(value) or isinstance(value, np.longdouble) and value.dtype.itemsize > 8:
                raise ValueError("Expected a finite binary64-compatible number")
            q = Fraction(float(value))
        elif isinstance(value, (int, np.integer)):
            q = Fraction(int(value))
        elif isinstance(value, Fraction):
            q = value
        else:
            raise ValueError("Expected a real integer, binary64 float or Fraction")
    except (ValueError, OverflowError) as exc:
        raise ValueError("Invalid exact coefficient") from exc
    if max(q.numerator.bit_length(), q.denominator.bit_length()) > 4096:
        raise ValueError("Exact coefficient exceeds the input bit budget")
    return format(q.numerator, "x"), format(q.denominator, "x")


def decoded(encoded):
    return Fraction(int(encoded[0], 16), int(encoded[1], 16))


def exact_vector(values):
    raw = np.asarray(values, dtype=object)
    if raw.ndim != 1 or not 1 <= len(raw) <= 257:
        raise ValueError("Expected an exact one-dimensional coefficient vector of degree 256 or less")
    return [ratio(v) for v in raw]


def sparse_terms(values, dimension, total_degree):
    if not hasattr(values, "items"):
        raise ValueError("Expected exponent tuple keys mapped to coefficients")
    terms = []
    for key, value in values.items():
        if not isinstance(key, tuple) or len(key) != dimension:
            raise ValueError("Coefficient exponent has the wrong number of variables")
        if any(isinstance(i, (bool, np.bool_)) for i in key):
            raise ValueError("Boolean exponent is not allowed")
        e = tuple(index(i) for i in key)
        if min(e) < 0 or sum(e) > total_degree:
            raise ValueError("Coefficient exponent exceeds the supported total degree")
        terms.append((e, ratio(value)))
    return terms
