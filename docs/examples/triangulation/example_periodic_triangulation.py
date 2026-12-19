"""读取平铺单元的顶点编号及周期偏移。"""

from sindre_cgal.periodic_triangulation import PeriodicDelaunay2

tri = PeriodicDelaunay2([[0.125, 0.25]])
ids, offsets = tri.get_simplices(2)
assert ids.shape == (2, 3) and offsets.shape == (2, 3, 2)
print("基本域内的三角形数：", len(ids))
