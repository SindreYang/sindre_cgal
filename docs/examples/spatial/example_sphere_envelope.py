"""求球体下包络在球心正下方的高度。"""

import numpy as np

from sindre_cgal.sphere_envelope import SphereEnvelope3

envelope = SphereEnvelope3([[0, 0, 3, 2]], upper=False)
heights, *_ = envelope.evaluate([[0, 0], [2, 0]])
np.testing.assert_allclose(heights, [1.0, 3.0])
print("下包络高度：", heights)
