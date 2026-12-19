"""比较起点不同的两个有向多边形环。"""

from sindre_cgal.polygon_properties import are_polygon_rings_cyclically_equal

ring = [[0, 0], [3, 0], [3, 2], [0, 2]]
assert are_polygon_rings_cyclically_equal(ring, ring[2:] + ring[:2])
print("两条环仅相差起点。")
