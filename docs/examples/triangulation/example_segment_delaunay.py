"""查询离点最近的线段身体或端点站位。"""

import numpy as np

from sindre_cgal.segment_delaunay import SegmentDelaunayGraph2

graph = SegmentDelaunayGraph2(segments=np.array([[[0.0, 0], [4, 0]]]))
queries = np.array([[-2.0, 1], [2, 1], [5, 1]])
sites, offsets, sources = graph.get_sites()
np.testing.assert_array_equal(sites[graph.get_nearest(queries)], [[0, 0, 0, 0], [0, 0, 4, 0], [4, 0, 4, 0]])
np.testing.assert_array_equal(offsets, [0, 1, 2, 3])
np.testing.assert_array_equal(sources, [0, 0, 0])

print("查询离点最近的线段身体或端点站位：验证通过")
