import numpy as np
import pytest

from sindre_cgal.alpha_shape import AlphaShape3D


TETRA = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])


@pytest.mark.parametrize("alpha", [0., .25, .5, .75])
def test_zero_weights_reproduce_unweighted_complex(alpha):
    basic = AlphaShape3D(TETRA)
    weighted = AlphaShape3D(TETRA, weights=np.zeros(4))
    for lhs, rhs in zip(basic.get_shape(alpha, regularized=False), weighted.get_shape(alpha, regularized=False)):
        if lhs.ndim == 2:
            assert {tuple(sorted(row)) for row in lhs} == {tuple(sorted(row)) for row in rhs}
        else:
            np.testing.assert_array_equal(lhs, rhs)
    assert len(weighted.get_hidden_vertices()) == len(basic.get_hidden_vertices()) == 0


def test_uniform_weight_shifts_power_threshold_to_negative_values():
    shape = AlphaShape3D(TETRA, weights=np.ones(4))
    assert any(np.isclose(shape.get_critical_alphas(), -.25))
    assert len(shape.get_shape(-.3)[0]) == 0
    c, b, _, _, _ = shape.get_shape(-.25)
    assert c.shape == (1, 4) and b.shape == (4, 3)
    np.testing.assert_array_equal(np.sort(c[0]), np.arange(4))
    xyz = TETRA[b]
    assert np.all(np.einsum("ij,ij->i", np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]),
                           TETRA.mean(axis=0) - xyz[:, 0]) < 0.)


def test_hidden_site_is_reported_and_never_counted_as_isolated():
    sites = np.vstack([TETRA[:2], [.25, .25, .25], TETRA[2:]])
    shape = AlphaShape3D(sites, weights=[0., 0., -10., 0., 0.])
    np.testing.assert_array_equal(shape.get_hidden_vertices(), [2])
    np.testing.assert_array_equal(shape.get_shape(0., regularized=False)[4], [0, 1, 3, 4])
    cells, *_ = shape.get_shape(10.)
    np.testing.assert_array_equal(np.sort(cells[0]), [0, 1, 3, 4])


@pytest.mark.parametrize("weights", [[0, 1], [0, 1, 2, np.nan], [[0], [0], [0], [0]]])
def test_invalid_weights(weights):
    with pytest.raises(ValueError, match="weight"):
        AlphaShape3D(TETRA, weights=weights)


def test_weighted_rejects_duplicate_coords_and_nonfinite_alpha():
    with pytest.raises(ValueError, match="Duplicate"):
        AlphaShape3D(np.vstack([TETRA, TETRA[0]]), weights=[0, 0, 0, 0, 10])
    with pytest.raises(ValueError, match="alpha.*finite"):
        AlphaShape3D(TETRA, weights=[0, 0, 0, 0]).get_shape(np.inf)
