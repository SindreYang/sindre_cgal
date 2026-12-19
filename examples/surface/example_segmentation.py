"""按面标量区分不连通的两个表面组件。"""

import numpy as np

from sindre_cgal.segmentation import segment_mesh

vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [3, 0, 0], [4, 0, 0], [3, 1, 0]])
faces = np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int32)
# 同一标量簇仍可按连通性产生不同的分段。
labels, count = segment_mesh((vertices, faces), scores=[0.5, 0.5], clusters=1)
assert count == 2 and set(labels) == {0, 1}

print("按面标量区分不连通的两个表面组件：验证通过")
