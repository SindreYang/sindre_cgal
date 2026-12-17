"""多维点、轴盒、球参考的 CGAL 最近/最远查询。"""
from operator import index

import numpy as np


def _rows(values):
    array=np.asarray(values,dtype=np.float64,order="C")
    if array.ndim!=2:
        raise ValueError("Expected an NxD coordinate array")
    return array


def _count_backend(k,farthest):
    if not isinstance(farthest,(bool,np.bool_)):
        raise TypeError("farthest must be a boolean")
    count=index(k)
    if not 0<=count<=np.iinfo(np.int32).max:
        raise ValueError("k must be a nonnegative int32 count")
    return count,bool(farthest)


class MetricPointKDTree:
    """CGAL 多维点索引，所有度量共用一棵树，保留原行号与重复坐标。

    支持 1..32 维；坐标允许为零，非零绝对值须在 [1e-20,1e30]。
    运算使用 binary64；不使用近似 epsilon。每行最多返回 k 个邻居，
    同分候选按原行号排序。原三维 PointKDTree API 与平方距离不变。
    """

    def __init__(self,points):
        from sindre_cgal import _metric_point_search

        rows=_rows(points)
        self._dimensions=rows.shape[1]
        self._tree=_metric_point_search.MetricIndex(rows)

    def get_neighbors(self,points,k,*,order=2.0,weights=None,farthest=False):
        """返回 (索引, 距离)，距离为 (sum(w*|x−q|**p))**(1/p)。

        p 为 1..8；默认 p=2、各轴权重 1。p=1 是 Manhattan 距离，
        自定义权重在 [1e-10,1e10]。这里返回距离而非平方。
        """
        count,reverse=_count_backend(k,farthest)
        w=np.ones(self._dimensions) if weights is None else np.asarray(weights,dtype=np.float64,order="C")
        if w.shape!=(self._dimensions,):
            raise ValueError("Expected one weight per axis")
        return self._tree.neighbors(_rows(points),count,float(order),w,reverse)

    def get_box_neighbors(self,lower,upper,k,*,farthest=False):
        """返回到每个轴对齐闭盒的 L1 距离；盒内点距离为零。"""
        count,reverse=_count_backend(k,farthest)
        return self._tree.box_neighbors(_rows(lower),_rows(upper),count,reverse)

    def get_sphere_neighbors(self,centers,radii,k,*,farthest=False):
        """返回 CGAL 球参考得分 max(||p−c||²−r²,0)，不是到球面的距离。

        球内与球面点同为零，半径为零时与平方欧氏距离一致。
        """
        count,reverse=_count_backend(k,farthest)
        q=_rows(centers)
        r=np.asarray(radii,dtype=np.float64,order="C")
        if r.shape!=(len(q),):
            raise ValueError("Expected one radius per query")
        return self._tree.sphere_neighbors(q,r,count,reverse)
