"""沿对角线将五边形面分为三角形和四边形。"""

import numpy as np

from sindre_cgal.polyhedral_facet_split import split_polyhedral_facet

vertices = np.array([[0.0, 0, 0], [2, 0, 0], [3, 1, 0], [1.5, 3, 0], [-1, 1, 0]])
offsets, corners, source = split_polyhedral_facet(vertices, [0, 5], list(range(5)), 0, 0, 2)
rings = [corners[a:b] for a, b in zip(offsets[:-1], offsets[1:])]
assert sorted(map(len, rings)) == [3, 4]
assert set(rings[0]).intersection(rings[1]) == {0, 2}
np.testing.assert_array_equal(source, [0, 0])

print("沿对角线将五边形面分为三角形和四边形：验证通过")
