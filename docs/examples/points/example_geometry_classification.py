"""用邻域特征区分线状点与面状点。"""

import numpy as np

from sindre_cgal.geometry_classification import GeometryRandomForest
from sindre_cgal.geometry_classification import get_pointset_eigenfeatures

t = np.linspace(-1.0, 1.0, 120)
line = np.column_stack((t + 10.0, np.zeros_like(t), np.zeros_like(t)))
x, y = np.meshgrid(np.linspace(-1.0, 1.0, 16), np.linspace(-1.0, 1.0, 16))
plane = np.column_stack((x.ravel(), y.ravel(), np.zeros(x.size)))
features = get_pointset_eigenfeatures(np.vstack((line, plane)), neighbors=14)
classes = np.r_[np.full(len(line), 18), np.full(len(plane), 29)]
holdout = np.arange(len(classes)) % 3 == 0
model = GeometryRandomForest(features[~holdout], classes[~holdout])
np.testing.assert_array_equal(model.predict(features[holdout]), classes[holdout])

print("用邻域特征区分线状点与面状点：验证通过")
