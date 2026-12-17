"""垂直片的极值及预分解边保留原生三维语义。"""
import numpy as np
import pytest

from sindre_cgal.triangle_envelope import TriangleEnvelope3


def test_vertical_triangle_is_a_supported_exact_height_interval():
    vertices = [[0, 0, 0], [2, 0, 0], [1, 0, 5]]
    with pytest.raises(ValueError, match="Vertical triangle"):
        TriangleEnvelope3(vertices, [[0, 1, 2]])
    query = [[0, 0], [0.5, 0], [1, 0], [1.5, 0], [1.5, 0.1]]
    lower = TriangleEnvelope3(vertices, [[0, 1, 2]], allow_vertical=True)
    upper = TriangleEnvelope3(vertices, [[0, 1, 2]], allow_vertical=True, upper=True)
    z, dim, off, source = lower.evaluate(query)
    np.testing.assert_allclose(z, [0, 0, 0, 0, np.nan])
    np.testing.assert_allclose(upper.evaluate(query)[0], [0, 2.5, 5, 2.5, np.nan])
    assert dim[-1] == -1
    assert off.tolist() == [0, 1, 2, 3, 4, 4]
    assert source.tolist() == [0, 0, 0, 0]


def test_predecomposed_xy_envelope_uses_supplied_edges_and_face_identity():
    vertices = [[0, 0, 0], [2, 0, 0], [1, 0, 5], [0, 2, 0]]
    query = [[0.5, 0], [1.5, 0], [0.25, 0.25]]
    explicit = TriangleEnvelope3.from_xy_monotone(vertices, [[0, 1, 3]],
                                                   segments=[[0, 2], [2, 1]], upper=True)
    mixed = TriangleEnvelope3(vertices, [[0, 1, 3], [0, 1, 2]], allow_vertical=True, upper=True)
    z, _, _, source = explicit.evaluate(query)
    np.testing.assert_allclose(z, mixed.evaluate(query)[0])
    assert source.tolist() == [1, 2, 0]
    with pytest.raises(ValueError, match="Vertical triangle"):
        TriangleEnvelope3.from_xy_monotone(vertices, [[0, 1, 2]])
