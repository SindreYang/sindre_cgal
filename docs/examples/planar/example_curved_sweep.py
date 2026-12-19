"""找出圆弧与水平直线段的切点。"""

import numpy as np

from sindre_cgal.curved_sweep import get_curve_intersection_events

arcs = [[[-1, 0], [0, 1], [1, 0]]]
segments = [[[-2, 1], [2, 1]]]
hits = get_curve_intersection_events(segments, arcs)
np.testing.assert_allclose(hits, [[0, 1]])
print("交点：", hits)
