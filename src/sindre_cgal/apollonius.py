"""二维加性有权 Voronoi 对偶图。"""
import numpy as np


def _rows(points, cols):
    """转换浮点坐标并拒绝隐式广播的坐标形状。"""
    rows = np.asarray(points, dtype=np.float64, order="C")
    if rows.ndim != 2 or rows.shape[1] != cols:
        raise ValueError(f"Expected input with shape (N, {cols})")
    return rows


class ApolloniusGraph2:
    """构建二维加性有权站点的可复用 Apollonius 图。

    sites 为 Nx3，列为 (x, y, weight)，权重可正可负，与坐标同单位。
    非负权重可理解为圆盘半径。查询使用 ||q-center|| - weight，不是到闭圆盘集合的
    非负距离，也不是平方距离减权重的 power 度量。允许空站点集。
    """

    def __init__(self, sites):
        from sindre_cgal import _apollonius_graph

        self._graph = _apollonius_graph.ApolloniusGraph2(
            _rows(sites, 3),
        )

    def get_nearest(self, queries):
        """输入 Mx2 查询点，返回长度 M 的 int32 原站点行号；空图返回 -1。

        几何并列时返回 CGAL 所选的一个可见站点，不保证最小行号。
        完全重复站点只保留最早行号作为查询代表。
        """
        return self._graph.get_nearest(_rows(queries, 2))

    def get_edges(self):
        """返回 CGAL 对偶图中排序去重的无向可见站点边，形状 (E, 2)。

        退化时沿用 CGAL 的剖分邻接，可能含用于三角化的边，不据此
        推断其对偶 Voronoi 边的长度。边两端都是原站点行号。
        """
        return self._graph.get_edges()

    def get_visible_indices(self):
        """返回排序后的可见站点代表行号。"""
        return self._graph.get_visible_indices()

    def get_hidden_indices(self):
        """返回其余行号，包含几何隐藏站点与重复输入。"""
        return self._graph.get_hidden_indices()

    def get_hidden_parents(self):
        """返回 (隐藏原站点, 原生存放它的可见站点) 映射；不把重复输入当作几何隐藏。"""
        return self._graph.get_hidden_parents()

    def get_dual_faces(self):
        """返回 (有限面三个原站点, 原生对偶圆心 x/y 与有符号权重)。"""
        return self._graph.get_dual_faces()

    def is_valid(self):
        """执行 CGAL 原生 Apollonius 图几何与拓扑有效性检查。"""
        return self._graph.is_valid()

    def get_voronoi_topology(self):
        """把当前原生 Apollonius 图直接交给 CGAL 加性权 Voronoi 适配器。"""
        from sindre_cgal.voronoi_2 import VoronoiTopology2

        return VoronoiTopology2(*self._graph.get_voronoi_topology())
