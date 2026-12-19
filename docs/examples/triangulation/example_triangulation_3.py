"""向三维 Delaunay 剖分插入新点并查询最近顶点。"""

import numpy as np

from sindre_cgal.triangulation_3 import DelaunayTriangulation3

points = np.vstack((np.zeros(3), np.eye(3)))
tri = DelaunayTriangulation3(points)
extra = tri.insert([0.1, 0.1, 0.1])
assert tri.get_nearest_vertex([0.1, 0.1, 0.1]) == extra
print("新顶点编号：", extra)
