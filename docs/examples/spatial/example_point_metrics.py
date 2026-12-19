"""在同一棵树上查询曼哈顿距离最近点。"""

from sindre_cgal.point_metrics import MetricPointKDTree

tree = MetricPointKDTree([[0, 3], [2, 2], [0, 3]])
ids, distance = tree.get_neighbors([[0, 0]], 2, order=1)
assert ids.tolist() == [[0, 2]] and distance.tolist() == [[3, 3]]
print("最近点原始编号：", ids)
