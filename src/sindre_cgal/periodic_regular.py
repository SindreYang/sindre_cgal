"""精确三维加权周期 Delaunay（正则）剖分。"""
import numpy as np


def get_periodic_regular_triangulation(points, weights, *, period=1., origin=None):
    """返回 (tetrahedra, offsets, representative_rows, hidden) 的 NumPy 数组。

    输入 (N,3) 坐标须位于半开立方体 [origin,origin+period)，不自动回绕。
    权重单位为长度平方；CGAL 要求严格 0 <= w < period²/64，包括被覆盖的点。
    tetrahedra 引用输入行，offsets 为 (T,4,3) 整数偏移；原始坐标加
    period*offsets 解开每个正向四面体。周期等价的副本不重复输出。

    同坐标最大权重胜出，平分时保留首行；representative_rows 映射各行至同坐标
    选中的代表（它也可能被别处更强站点遮蔽）。hidden 为逐行布尔掩码，
    True 表示该行未出现在剖分（同坐标冗余或真正被权重遮蔽）。
    原生精确核处理几何，不能保证共同幂球界上的剖分组合唯一。
    """
    from sindre_cgal import _periodic_regular_3

    x=np.asarray(points,dtype=np.float64,order="C")
    w=np.asarray(weights,dtype=np.float64,order="C")
    if x.ndim!=2 or x.shape[1]!=3 or w.shape!=(len(x),):
        raise ValueError("Expected (N,3) periodic points and (N,) weights")
    center=np.zeros(3,dtype=np.float64) if origin is None else np.asarray(origin,dtype=np.float64)
    if center.shape!=(3,):
        raise ValueError("Expected three-dimensional periodic origin")
    cell,off,representative,hidden=_periodic_regular_3.triangulate(x,w,center,float(period))
    return cell,off.reshape(-1,4,3),representative,hidden.astype(bool,copy=False)
