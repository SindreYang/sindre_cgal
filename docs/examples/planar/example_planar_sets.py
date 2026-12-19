"""判断点在有孔多边形的内、外还是边界。"""

from sindre_cgal.planar_sets import PlanarPolygonSet

outer = [[0, 0], [6, 0], [6, 6], [0, 6]]
hole = [[2, 2], [4, 2], [4, 4], [2, 4]]
region = PlanarPolygonSet([[outer, hole]])
values = region.get_point_relations([[1, 1], [2, 2], [3, 3]])
assert values.tolist() == [1, 0, -1]
print("内、边界、洞内：", values)
