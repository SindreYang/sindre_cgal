"""提取两个四面体之间的异材料共享面。"""

import numpy as np

from sindre_cgal.material_interfaces import get_material_interfaces

vertices = np.array([[0.0, 0, -1], [0, 0, 1], [1, 0, 0], [0, 1, 0], [-1, 0, 0]])
cells = np.array([[0, 1, 2, 3], [0, 1, 3, 4]], dtype=np.int32)
faces, owners, sides, _ = get_material_interfaces(vertices, cells, [2, 9])
crossing = np.flatnonzero(np.all(sides == [2, 9], axis=1))
assert len(crossing) == 1
assert set(faces[crossing[0]]) == {0, 1, 3}
np.testing.assert_array_equal(owners[crossing[0]], [0, 1])

print("提取两个四面体之间的异材料共享面：验证通过")
