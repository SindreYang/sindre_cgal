"""将四边形的两对对边粘合成环面。"""

import numpy as np

from sindre_cgal.polygon_gluings import analyze_polygon_edge_gluings

surface = analyze_polygon_edge_gluings([4], [[0, 2], [1, 3]])
# 各列是顶点数、边数、面数、边界环数、欧拉示性数和亏格。
np.testing.assert_array_equal(surface.components, [[1, 2, 1, 0, 0, 1]])

print("将四边形的两对对边粘合成环面：验证通过")
