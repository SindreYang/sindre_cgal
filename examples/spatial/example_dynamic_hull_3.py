"""向平面点集插入一点，将凸包更新为四面体。"""

from sindre_cgal.dynamic_hull_3 import DelaunayHull3

hull = DelaunayHull3([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
assert hull.get_dimension() == 2
hull.insert([[0, 0, 1]])
assert hull.get_faces().shape == (4, 3)
print("插入后的凸包维数：", hull.get_dimension())
