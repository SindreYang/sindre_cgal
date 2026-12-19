"""用六个坐标轴端点生成球面 Delaunay 三角剖分。"""

import numpy as np

from sindre_cgal.spherical_triangulation import SphericalDelaunay

points = np.vstack((np.eye(3), -np.eye(3)))
state = SphericalDelaunay(points, mode="direct")
assert state.is_valid() and state.get_location([1, 0, 0])[0] == "vertex"
print("球面剖分维数：", state.get_dimension())
