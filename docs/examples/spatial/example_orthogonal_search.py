"""查找半开矩形内所有点的原始行号。"""

from sindre_cgal.orthogonal_search import OrthogonalSearchIndex

points = [[0, 0], [1, 0], [0, 0], [2, 1], [1, 2]]
index = OrthogonalSearchIndex(points)
ids = index.get_window_matches([0, 0], [2, 2])
assert ids.tolist() == [0, 1, 2]
print("命中点编号（保留重复点）：", ids)
