import numpy as np
import pytest

from compas_cgal.parameterization import parameterize_disk


V = [[0., 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [.5, .5, .1]]
F = [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]


@pytest.mark.parametrize("method", ["mean_value", "tutte", "authalic", "conformal", "lscm"])
def test_uv_disk_preserves_rows_and_nonzero_face_orientation(method):
    uv = parameterize_disk((V, F), method=method)
    assert uv.shape == (5, 2) and np.isfinite(uv).all()
    tri = uv[F]
    a, b = (tri[:, 1] - tri[:, 0]), (tri[:, 2] - tri[:, 0])
    assert np.all(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0] > 0)


def test_uv_rejects_closed_surface():
    v = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
    f = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
    with pytest.raises(ValueError, match="disk"):
        parameterize_disk((v, f))


def test_uv_rejects_isolated_vertex():
    with pytest.raises(ValueError, match="isolated"):
        parameterize_disk((V + [[2, 2, 2]], F))
