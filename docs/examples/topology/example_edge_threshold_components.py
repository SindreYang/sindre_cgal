"""按显式短边分组而不将重合的独立点合并。"""

import numpy as np

from sindre_cgal.edge_threshold_components import get_edge_threshold_components

points = np.array([[0.0, 0], [1.0, 0], [2.0, 0], [2.0, 0]])
edges = np.array([[0, 1], [1, 2]], dtype=np.int32)
labels, sizes = get_edge_threshold_components(points, edges, 1.0)
np.testing.assert_array_equal(labels, [0, 0, 0, 3])
np.testing.assert_array_equal(sizes, [3, 3, 3, 1])

print("按显式短边分组而不将重合的独立点合并：验证通过")
