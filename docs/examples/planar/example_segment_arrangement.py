"""从线段布置中定位交点并找回来源。"""

import numpy as np

from sindre_cgal.segment_arrangement import SegmentArrangement2

segments = np.array([[[0.0, 0], [4, 0]], [[2, -1], [2, 1]]])
arrangement = SegmentArrangement2(segments)
geometry = arrangement.get_geometry()
assert len(geometry.vertices) == 5 and len(geometry.halfedges) == 8
cells, offsets, sources = arrangement.locate([[2.0, 0], [3, 0], [5, 5]])
np.testing.assert_array_equal(cells[:, 0], [0, 1, 2])  # 顶点、边、面。
np.testing.assert_array_equal(offsets, [0, 2, 3, 3])
np.testing.assert_array_equal(sources, [0, 1, 0])

print("从线段布置中定位交点并找回来源：验证通过")
