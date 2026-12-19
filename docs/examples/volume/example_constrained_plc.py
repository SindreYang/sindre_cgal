"""在四边形约束面和一个顶点之间生成四面体。"""

from sindre_cgal.constrained_plc import ConstrainedPLC

points = [[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [1, 1, 2]]
plc = ConstrainedPLC(points, [[0, 1, 2, 3]])
cells = plc.get_cells()
assert plc.is_valid() and plc.is_conforming() and cells.shape[1] == 4
print("四面体数：", len(cells))
