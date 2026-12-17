"""CGAL 全单调矩阵与有序矩阵族查询。"""
import numpy as np


def get_monotone_matrix_extrema(matrix, *, objective="maximum"):
    """逐行返回全单调矩阵最大/最小值的列号，并列取最左。

    输入是有限二维矩阵。全单调是指任意子矩阵的最左极值列号随行
    不减。入口检查此条件，预算为 2000 万次比较。
    """
    from sindre_cgal import _matrix_search

    if objective not in ("maximum","minimum"):
        raise ValueError("objective must be maximum or minimum")
    values=np.asarray(matrix,dtype=np.float64,order="C")
    if values.ndim!=2:
        raise ValueError("Expected a 2D matrix")
    return _matrix_search.row_extrema(values,objective=="minimum")


def get_sorted_matrix_match(matrices, bound=None, *, predicate=None):
    """在有序矩阵族中返回最小可行值及 (矩阵号, 行号, 列号)。

    矩阵双轴均非递减。返回 (值, 矩阵号, 行号, 列号)，无命中返回
    None；相同值按原输入字典序取首项。应选择数值下界（含临界值）
    或布尔单调谓词之一。谓词按升序对每个不同输入值调用一次，并
    验证只能从 False 变为 True。所有索引从零开始。
    """
    from sindre_cgal import _matrix_search

    if (bound is None)==(predicate is None):
        raise ValueError("Provide exactly one bound or monotonic predicate")
    data=[np.asarray(item,dtype=np.float64,order="C") for item in matrices]
    if any(item.ndim!=2 for item in data):
        raise ValueError("Expected a sequence of 2D matrices")
    if predicate is None:
        return _matrix_search.lower_bound(data,float(bound))
    if not callable(predicate):
        raise TypeError("predicate must be callable")

    def evaluate(value):
        result=predicate(value)
        if not isinstance(result,(bool,np.bool_)):
            raise TypeError("Feasibility predicate must return a bool")
        return bool(result)

    return _matrix_search.find_feasible(data,evaluate)
