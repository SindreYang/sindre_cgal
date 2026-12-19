"""用四叉树给二维样本分配叶节点。"""

import numpy as np

from sindre_cgal.point_orthtree import partition_points

points = np.array([[0.0, 0], [2, 0], [0, 2], [2, 2]])
boxes, parent, children, leaves = partition_points(points, max_depth=3, max_points=1)
assert parent[0] == -1 and len(np.unique(leaves)) == len(points)
np.testing.assert_array_equal(children[leaves], -1)
assert np.all((boxes[leaves, 0] <= points) & (points <= boxes[leaves, 1]))

print("用四叉树给二维样本分配叶节点：验证通过")
