"""生成属二基本域并为双曲三角网格建立缝合关系。"""

import numpy as np

from sindre_cgal.hyperbolic_surface import generate_genus2_hyperbolic_domain
from sindre_cgal.hyperbolic_surface import triangulate_genus2_hyperbolic_domain

domain = generate_genus2_hyperbolic_domain(9)
result = triangulate_genus2_hyperbolic_domain(domain)
assert domain.shape == (4, 2)
assert result.lifted_faces.shape == (6, 3, 2)
assert np.all(np.linalg.norm(result.lifted_faces, axis=2) < 1.0)
# 九条商空间边各出现两次，分别属于相邻面对应的边侧。
np.testing.assert_array_equal(np.bincount(result.edge_ids.ravel()), np.full(9, 2))

print("生成属二基本域并为双曲三角网格建立缝合关系：验证通过")
