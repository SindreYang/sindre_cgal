"""CGAL 精确线性规划与凸二次规划。"""
from fractions import Fraction

import numpy as np


def _decode_fraction(pair):
    return Fraction(int(pair[0], 16), int(pair[1], 16))


class QuadraticProgramSolution:
    """持有已求解的原生证书；可用另一个模型复验，不重新求解。"""

    def __init__(self, native):
        self._native = native

    def get_result(self):
        """返回可序列化结果。所有数值/证书以 Fraction 表示，不转 float64。

        status: optimal / infeasible / unbounded。最优解包含变量、目标值、
        基变量/约束的零基索引以及按约束行的拉格朗日乘子。不可行解的
        证书是按约束行的 Farkas 乘子。无界解的 variables 是一个可行点，
        certificate 是按变量排序的下降射线方向。后两类没有最优目标值。
        证书向量允许任意正缩放；退化时基和解不保证唯一。
        """
        status, iterations, x, value, basis_x, basis_rows, cert = self._native.get_snapshot()
        return {
            "status": ("optimal", "infeasible", "unbounded")[status],
            "iterations": iterations,
            "variables": tuple(map(_decode_fraction, x)) if status != 1 else None,
            "objective": _decode_fraction(value) if value is not None else None,
            "basic_variables": tuple(basis_x) if status == 0 else None,
            "basic_constraints": tuple(basis_rows) if status == 0 else None,
            "certificate": tuple(map(_decode_fraction, cert)),
        }


class QuadraticProgram:
    """静态数值模型：最小化 0.5*x'H*x + linear'x + constant，满足 A*x rel b。

    hessian=None 表示线性规划；否则要求浮点输入对应的精确 Hessian
    对称、半正定。A 每行一条约束；relations 可取 <=、==、>=，默认 <=。
    一般变量默认无界，lower/upper 可给标量或逐变量数组。设
    nonnegative=True 则走原生非负变量专用求解器，不再传其他变量边界。
    支持 1..128 个变量，最多 512 条约束。输入统一转 float64，证书对
    这些二进制值精确，不等同于对原始十进制文本精确。
    """

    def __init__(
        self, linear, A=None, b=None, *, hessian=None, relations=None,
        lower=None, upper=None, nonnegative=False, constant=0.0
    ):
        from sindre_cgal import _quadratic_program

        c = np.asarray(linear, dtype=np.float64, order="C")
        if c.ndim != 1 or not 1 <= len(c) <= 128:
            raise ValueError("Expected 1..128 linear coefficients")
        if not isinstance(nonnegative, (bool, np.bool_)):
            raise TypeError("nonnegative must be a boolean")
        if nonnegative and (lower is not None or upper is not None):
            raise ValueError("Do not set bounds when using the specialized nonnegative solver")
        if (A is None) != (b is None):
            raise ValueError("A and b must both be provided, or both omitted")
        a = np.empty((0, len(c))) if A is None else np.asarray(A, dtype=np.float64, order="C")
        rhs = np.empty(0) if b is None else np.asarray(b, dtype=np.float64, order="C")
        if a.ndim != 2 or a.shape[1] != len(c) or not 0 <= len(a) <= 512 or rhs.shape != (len(a),):
            raise ValueError("Expected (M,N) A and (M,) b with M <= 512")
        h = np.empty((0,0)) if hessian is None else np.asarray(hessian, dtype=np.float64, order="C")
        if hessian is not None and h.shape != (len(c), len(c)):
            raise ValueError("Expected a square Hessian matching the number of variables")
        relation_codes = {"<=": -1, "==": 0, ">=": 1}
        if relations is None or isinstance(relations, str):
            labels = ("<=" if relations is None else relations,) * len(a)
            if relations is not None and relations not in relation_codes:
                raise ValueError("Each constraint relation must be one of <=, ==, or >=")
        else:
            labels = tuple(relations)
        if len(labels) != len(a):
            raise ValueError("Expected one relation for each constraint")
        try:
            r = np.array([relation_codes[label] for label in labels], dtype=np.int32)
        except (KeyError, TypeError) as error:
            raise ValueError("Each constraint relation must be one of <=, ==, or >=") from error

        def bound(value, default):
            if value is None:
                return np.full(len(c), default)
            arr = np.asarray(value, dtype=np.float64, order="C")
            if arr.ndim == 0:
                return np.full(len(c), arr.item())
            if arr.shape != c.shape:
                raise ValueError("Expected a scalar or one bound per variable")
            return arr

        self._native = _quadratic_program.make_model(
            c, a, rhs, r, h, bound(lower, 0.0 if nonnegative else -np.inf),
            bound(upper, np.inf), float(constant), bool(nonnegative),
        )

    def solve(self, *, pricing="bland"):
        """选择 bland、dantzig、partial_dantzig、filtered_dantzig、
        partial_filtered_dantzig 或 CGAL default。默认 bland，使用精确选元。
        过滤选元模式对极端缩放的模型拒绝运行，可改用精确模式。
        """
        from sindre_cgal import _quadratic_program

        return QuadraticProgramSolution(_quadratic_program.solve(self._native, pricing))

    def verify(self, solution):
        """用当前模型复验同模式的活证书，而不是比较两次计算的布尔结论。"""
        if not isinstance(solution, QuadraticProgramSolution):
            raise TypeError("Expected a QuadraticProgramSolution")
        return solution._native.verify(self._native)


def solve_quadratic_program(linear, A=None, b=None, *, pricing="bland", **model_options):
    """一次性求解并返回独立于原生句柄的结果；可用于隔离进程池。"""
    return QuadraticProgram(linear, A, b, **model_options).solve(pricing=pricing).get_result()
