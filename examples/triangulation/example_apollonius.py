"""在加性加权近邻图中查询最近圆盘。"""

import numpy as np

from sindre_cgal.apollonius import ApolloniusGraph2

# 每行包含圆心和半径；比较的是到圆周的有符号距离，不是幂距离。
sites = np.array([[1.0, 0, 0.1], [3, 2, 2.8], [0, 9, 0]])
graph = ApolloniusGraph2(sites)
query = np.array([[0.0, 0], [1, 0], [0, 9]])
expected = (np.linalg.norm(query[:, None] - sites[None, :, :2], axis=2) - sites[:, 2]).argmin(axis=1)
np.testing.assert_array_equal(graph.get_nearest(query), expected)
assert expected[0] == 1  # 欧氏中心最近的是第 0 个，权重让选择变为第 1 个。

print("在加性加权近邻图中查询最近圆盘：验证通过")
