"""原生 Apollonius 隐藏归属和有符号对偶几何。"""

import numpy as np

from sindre_cgal.apollonius import ApolloniusGraph2


def test_apollonius_hidden_parent_is_native_distinct_from_duplicate():
    graph = ApolloniusGraph2([[0, 0, 3], [0.25, 0.25, 0.5], [0.25, 0.25, 0.5], [10, 0, 1]])
    assert graph.is_valid()
    np.testing.assert_array_equal(graph.get_hidden_indices(), [1, 2])
    np.testing.assert_array_equal(graph.get_hidden_parents(), [[1, 0]])
    assert graph.get_dual_faces()[0].shape == (0, 3)


def test_apollonius_dual_face_uses_additive_not_power_distance():
    sites = np.asarray([[0, 0, 0.5], [4, 0, 1.25], [0, 5, 0.75]])
    graph = ApolloniusGraph2(sites)
    assert graph.is_valid()
    faces, dual = graph.get_dual_faces()
    assert faces.shape == (1, 3) and set(faces[0]) == {0, 1, 2}
    assert dual.shape == (1, 3) and np.isfinite(dual).all()
    values = np.linalg.norm(sites[faces[0], :2] - dual[0, :2], axis=1) - sites[faces[0], 2]
    np.testing.assert_allclose(values, values[0], atol=1e-10)
