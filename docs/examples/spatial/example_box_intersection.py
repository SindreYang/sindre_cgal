"""批量区分闭盒接触与半开盒重叠。"""

import numpy as np

from sindre_cgal.box_intersection import get_box_overlap_pairs

boxes = np.array([[[0.0, 0], [1, 1]], [[1, 1], [2, 2]], [[0.25, 0.25], [0.75, 0.75]]])
np.testing.assert_array_equal(get_box_overlap_pairs(boxes), [[0, 1], [0, 2]])
np.testing.assert_array_equal(get_box_overlap_pairs(boxes, topology="half_open"), [[0, 2]])

print("批量区分闭盒接触与半开盒重叠：验证通过")
