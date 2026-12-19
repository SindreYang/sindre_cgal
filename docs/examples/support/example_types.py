"""以公开类型别名注解顶点和面数组。"""

import numpy as np

from sindre_cgal.measure import mesh_area
from sindre_cgal.types import VerticesFacesNumpy

# VerticesFacesNumpy 是供类型检查器使用的别名，而不是运行时网格类。
mesh: VerticesFacesNumpy = (
    np.array([[0.0, 0, 0], [2, 0, 0], [0, 3, 0]], dtype=np.float64),
    np.array([[0, 1, 2]], dtype=np.int64),
)
vertices, faces = mesh
assert vertices.dtype == np.float64 and faces.dtype.kind == "i"
np.testing.assert_allclose(mesh_area(mesh), 3.0)

print("以公开类型别名注解顶点和面数组：验证通过")
