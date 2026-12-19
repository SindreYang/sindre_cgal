"""求交叉线段的下包络及每段来源。"""

import numpy as np

from sindre_cgal.segment_envelope import get_segment_envelope

lines = np.array([[[0.0, 0], [2, 2]], [[0, 2], [2, 0]]])
edges, vertices, edge_offsets, edge_sources, *_ = get_segment_envelope(lines, side="lower")
np.testing.assert_allclose(vertices, [[0, 0], [1, 1], [2, 0]])
np.testing.assert_allclose(edges, [[[0, 0], [1, 1]], [[1, 1], [2, 0]]])
np.testing.assert_array_equal(edge_offsets, [0, 1, 2])
np.testing.assert_array_equal(edge_sources, [0, 1])

print("求交叉线段的下包络及每段来源：验证通过")
