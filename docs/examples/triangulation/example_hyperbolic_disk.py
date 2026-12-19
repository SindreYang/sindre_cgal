"""区分双曲圆盘中过中心和不过中心的测地线。"""

from sindre_cgal.hyperbolic_disk import get_geodesic

diameter = get_geodesic([0.0, 0.0], [0.25, 0.0])
arc = get_geodesic([0.25, 0.0], [0.0, 0.25])
assert diameter["kind"] == "diameter" and arc["kind"] == "circle"
print("测地线类型：", diameter["kind"], arc["kind"])
