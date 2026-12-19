"""检测并报告三角汤中发生自相交的原始面。"""

import numpy as np

from sindre_cgal.repair import get_self_intersections

vertices = np.array(
    [
        [0.0, 0, 0],
        [2, 0, 0],
        [0, 2, 0],
        [0.5, 0.25, -1],
        [0.5, 0.25, 1],
        [0.5, 1, 0],
        [3, 0, 0],
        [4, 0, 0],
        [3, 1, 0],
    ]
)
faces = np.array([[0, 1, 2], [3, 4, 5], [6, 7, 8]], dtype=np.int32)
pairs = get_self_intersections(vertices, faces)
# 返回的是相交面索引，不是新的网格；远离交线的第 3 面不会出现。
assert {tuple(sorted(pair)) for pair in pairs} == {(0, 1)}

print("检测并报告三角汤中发生自相交的原始面：验证通过")
