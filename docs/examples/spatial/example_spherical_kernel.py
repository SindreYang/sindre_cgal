"""求圆与其所在平面的交集。"""

from sindre_cgal import spherical_kernel as sk

equator = sk.Circle3.from_center([0.0, 0.0, 0.0], 5.0, [0.0, 0.0, 1.0])
plane = sk.Plane3.from_equation([0.0, 0.0, 1.0, 0.0])
result = sk.intersect(equator, plane)
assert [item[0] for item in result] == ["circle"]
print("圆与所在平面的交集仍是圆：", result[0][0])
