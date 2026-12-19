"""安全包围不能用单个浮点数精确表达的距离。"""

import numpy as np

from sindre_cgal.point_distance_bounds import get_point_distance_bounds

origins = np.array([[0.0, 0], [0, 0]])
targets = np.array([[3.0, 4], [1, 1]])
bounds = get_point_distance_bounds(origins, targets)
np.testing.assert_array_equal(bounds[0], [5.0, 5.0])
lo, hi = bounds[1]
assert lo <= np.sqrt(2.0) <= hi and hi == np.nextafter(lo, np.inf)

print("安全包围不能用单个浮点数精确表达的距离：验证通过")
