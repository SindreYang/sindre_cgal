"""在十字交点和 T 形连接处切分线段。"""

import numpy as np

from sindre_cgal.planar_segments import get_segment_intersection_points
from sindre_cgal.planar_segments import split_segments_at_intersections

segments = np.array([[[0.0, 0], [6, 0]], [[2, -1], [2, 1]], [[4, 0], [4, 3]]])
np.testing.assert_array_equal(get_segment_intersection_points(segments), [[2, 0], [4, 0]])
pieces = split_segments_at_intersections(segments)
assert len(pieces) == 6
assert {tuple(p) for p in pieces.reshape(-1, 2)} >= {(2, 0), (4, 0)}
np.testing.assert_allclose(np.linalg.norm(pieces[:, 0] - pieces[:, 1], axis=1).sum(), 11.0)

print("在十字交点和 T 形连接处切分线段：验证通过")
