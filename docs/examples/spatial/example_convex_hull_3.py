"""从含内部点的点集中取出凸包顶点的原始编号。"""

from sindre_cgal.convex_hull_3 import get_convex_hull_vertex_indices

points = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.1, 0.1, 0.1]]
indices = get_convex_hull_vertex_indices(points)
assert set(indices) == {0, 1, 2, 3}
print("凸包顶点：", sorted(indices))
