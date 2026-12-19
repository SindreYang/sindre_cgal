"""区分两条共线线段的重合部分与单点相交。"""

from sindre_cgal import circular_kernel as ck

a = ck.LineArc2.from_points([[-2.0, 0.0], [0.0, 0.0]])
b = ck.LineArc2.from_points([[-1.0, 0.0], [2.0, 0.0]])
hit = ck.intersect(a, b)
assert [item[0] for item in hit] == ["line_arc"]
print("交集类型：", hit[0][0])
