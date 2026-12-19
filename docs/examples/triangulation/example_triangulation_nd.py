"""在四维空间中识别一个实际只张成平面的点集。"""

from sindre_cgal.triangulation_nd import TriangulationND

points = [[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0]]
tri = TriangulationND(points)
assert tri.is_valid() and tri.get_dimension() == 2
print("内在维数：", tri.get_dimension())
