"""为四面体的每个原始面计算多尺度分类特征。"""

import numpy as np

from sindre_cgal.geometry_classification_modes import get_mesh_classification_features

vertices = np.vstack((np.zeros(3), np.eye(3)))
faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
values, names = get_mesh_classification_features((vertices, faces), scales=2, voxel_size=0.1)
assert values.shape == (4, len(names)) and np.isfinite(values).all()
print("特征矩阵形状：", values.shape)
