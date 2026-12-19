"""用 RANSAC 拟合带法向的平面点云。"""

import numpy as np

from sindre_cgal.shape_ransac import PlaneModel
from sindre_cgal.shape_ransac import detect_pointset_shapes_ransac

x, y = np.meshgrid(np.linspace(-1.0, 1.0, 15), np.linspace(-1.0, 1.0, 16), indexing="ij")
points = np.column_stack((x.ravel(), y.ravel(), np.full(x.size, 2.0)))
normals = np.tile([0.0, 0, 1], (len(points), 1))
labels, models = detect_pointset_shapes_ransac(
    points,
    normals,
    models="plane",
    epsilon=0.001,
    cluster_epsilon=0.65,
    min_points=70,
    seed=17,
)
assert len(models) == 1 and isinstance(models[0], PlaneModel)
np.testing.assert_array_equal(labels, np.zeros(len(points), dtype=int))

print("用 RANSAC 拟合带法向的平面点云：验证通过")
