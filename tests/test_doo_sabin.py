"""原生 Doo-Sabin DQQ 的解析点、混合多边形和开放边界回归。"""

from collections import Counter

import numpy as np
import pytest

from sindre_cgal.subdivision import mesh_subdivide_doo_sabin


def _edge_incidence(faces):
    return Counter(tuple(sorted((a, b))) for f in faces for a, b in zip(f, f[1:] + f[:1]))


def test_open_triangle_matches_doo_sabin_corner_weights():
    v = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0]])
    f = [[0, 1, 2]]
    nv, nf = mesh_subdivide_doo_sabin((v, f))
    assert len(nf) == 1 and len(nf[0]) == 3
    points = nv[nf[0]]
    expected = 0.5 * v + v.sum(axis=0) / 6.
    for row in expected:
        assert np.linalg.norm(points - row, axis=1).min() < 1e-12
    assert len(_edge_incidence(nf)) == 3
    assert set(_edge_incidence(nf).values()) == {1}
    np.testing.assert_array_equal(v, [[0., 0, 0], [1, 0, 0], [0, 1, 0]])
    assert f == [[0, 1, 2]]


def test_closed_tetrahedron_has_triangle_and_quad_output_without_triangulation():
    v = np.vstack((np.zeros((1, 3)), np.eye(3)))
    f = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
    nv, nf = mesh_subdivide_doo_sabin((v, f))
    assert np.isfinite(nv).all()
    assert Counter(map(len, nf)) == {3: 8, 4: 6}
    assert set(_edge_incidence(nf).values()) == {2}
    assert len(nv) - len(_edge_incidence(nf)) + len(nf) == 2


def test_doo_sabin_zero_steps_preserves_mixed_polygons_exactly():
    v = np.array([[0., 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [-1, 0, 0]])
    f = [[0, 1, 2, 3], [0, 3, 4]]
    out_v, out_f = mesh_subdivide_doo_sabin((v, f), k=0)
    assert out_f == f and out_f is not f
    np.testing.assert_array_equal(out_v, v)
    assert not np.shares_memory(out_v, v)


@pytest.mark.parametrize("faces,k", [([[0, 1, 3]], 1), ([[0, 1, 0]], 1), ([[0., 1., 2.]], 1), ([[0, 1, 2]], -1)])
def test_doo_sabin_rejects_invalid_indices_and_iteration_count(faces, k):
    with pytest.raises(ValueError):
        mesh_subdivide_doo_sabin((np.eye(3), faces), k=k)
