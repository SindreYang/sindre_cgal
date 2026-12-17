"""静态半开正交空间索引。"""
import numpy as np


class OrthogonalSearchIndex:
    """静态索引 1..3 维点、半开区间盒或混合轴，每次查询均返回原行号。

    仅传 lower 时各轴是点。传 lower、upper 时各轴默认是区间。
    混合模式用 axes 指定每轴 "point" 或 "interval"。点轴上下界相同；
    区间轴必须严格递增，左闭右开。支持重复输入，每条保留自己的行号。
    """

    def __init__(self, lower, upper=None, *, axes=None):
        from sindre_cgal import _orthogonal_search

        lo=np.asarray(lower,dtype=np.float64,order="C")
        hi=lo if upper is None else np.asarray(upper,dtype=np.float64,order="C")
        if lo.ndim!=2 or lo.shape!=hi.shape or not 1<=lo.shape[1]<=3:
            raise ValueError("Expected matching NxD bounds in dimension 1..3")
        if axes is None:
            modes=("point" if upper is None else "interval",)*lo.shape[1]
        else:
            modes=tuple(axes)
        if len(modes)!=lo.shape[1] or any(axis not in ("point","interval") for axis in modes):
            raise ValueError("Each axis must be point or interval")
        self._index=_orthogonal_search.Index(lo,hi,np.array(
            [axis=="interval" for axis in modes],dtype=np.int32,
        ))

    def _query(self, lower, upper, enclosing):
        lo=np.asarray(lower,dtype=np.float64,order="C")
        hi=np.asarray(upper,dtype=np.float64,order="C")
        if lo.ndim!=1 or hi.ndim!=1:
            raise ValueError("Expected lower and upper query vectors")
        return self._index.query(lo,hi,enclosing)

    def get_window_matches(self, lower, upper):
        """各点轴在窗口内，且各区间轴与窗口严格相交。空窗口返回空数组。"""
        return self._query(lower,upper,False)

    def get_window_enclosing(self, lower, upper):
        """各点轴在窗口内，且各区间轴包含整个窗口。空窗口返回空数组。"""
        return self._query(lower,upper,True)
