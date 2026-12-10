"""三维有界闭壳体的 Minkowski 和。"""
from ._mesh_query import _query_mesh_arrays


def get_minkowski_sum(left, right):
    """接受两个一致朝外的闭合三角壳，返回和体的顶点/三角面数组。

    和体是 a+b 的点集，不是并集。每个输入必须是单个连通流形壳，
    非凸输入可用。内部使用精确 Nef 运算；输出 float64 后再次检查。
    如果和体含多个不连通的边界壳（如封闭内腔），或不能无退化地
    转为 float64 单壳，则报错，不静默删除壳面。复杂体的时间可很高。
    """
    from ._minkowski_sum_3 import add

    return add(*_query_mesh_arrays(left), *_query_mesh_arrays(right))
