"""从世界坐标中的种子沿均匀向量场追踪流线。"""

import numpy as np

from sindre_cgal.streamlines import StreamlineStop
from sindre_cgal.streamlines import trace_streamlines

field = np.tile([7.0, 0], (4, 5, 1))
curves, stops = trace_streamlines(field, [[12, -3.5]], origin=(10, -5), spacing=(2, 1), step=0.7)
line = curves[0]
np.testing.assert_allclose(line[[0, -1]], [[10, -3.5], [18, -3.5]])
np.testing.assert_allclose(line[:, 1], -3.5)
np.testing.assert_array_equal(stops, [[StreamlineStop.BOUNDARY, StreamlineStop.BOUNDARY]])

print("从世界坐标中的种子沿均匀向量场追踪流线：验证通过")
