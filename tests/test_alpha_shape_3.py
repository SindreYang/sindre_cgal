import numpy as np
import pytest

from sindre_cgal.alpha_shape import AlphaShape3D


TETRA = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])


def test_alpha_at_tetra_radius_has_positive_cells_and_outward_boundary():
    sites = TETRA[[2, 0, 3, 1]]
    shape = AlphaShape3D(sites)
    cells, boundary, facets, edges, vertices = shape.get_shape(.75)
    assert cells.shape == (1, 4) and boundary.shape == (4, 3)
    assert facets.shape == (0, 3) and edges.shape == (0, 2) and vertices.shape == (0,)
    np.testing.assert_array_equal(np.sort(cells[0]), [0, 1, 2, 3])
    p = sites[cells[0]]
    assert np.linalg.det(p[1:] - p[0]) == pytest.approx(1.)
    xyz = sites[boundary]
    normal = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])
    assert np.all(np.einsum("ij,ij->i", normal, sites.mean(axis=0) - xyz[:, 0]) < 0.)
    assert all(x.dtype == np.int32 for x in (cells, boundary, facets, edges, vertices))


def test_general_mode_reports_low_dimensional_parts_and_is_reusable():
    shape = AlphaShape3D(TETRA)
    c, b, f, e, v = shape.get_shape(0., regularized=False)
    assert not any(map(len, [c, b, f, e]))
    np.testing.assert_array_equal(v, [0, 1, 2, 3])

    c, b, f, e, v = shape.get_shape(.25, regularized=False)
    assert not any(map(len, [c, b, f, v]))
    np.testing.assert_array_equal(e, [[0, 1], [0, 2], [0, 3]])
    assert all(len(x) == 0 for x in shape.get_shape(.5))
    c, b, f, e, v = shape.get_shape(.5, regularized=False)
    assert not any(map(len, [c, b, e, v]))
    np.testing.assert_array_equal(f, [[0, 1, 2], [0, 1, 3], [0, 2, 3]])
    np.testing.assert_array_equal(shape.get_shape(0, regularized=False)[4], [0, 1, 2, 3])


def test_alpha_spectrum_and_separate_solid_components():
    sites = np.vstack([TETRA, TETRA + [10, 0, 0]])
    shape = AlphaShape3D(sites)
    values = shape.get_critical_alphas()
    assert np.all(np.isfinite(values)) and np.all(np.diff(values) >= 0)
    assert any(np.isclose(values, .75))
    c, b, f, e, v = shape.get_shape(.75)
    assert c.shape == (2, 4) and b.shape == (8, 3)
    assert {tuple(sorted(x)) for x in c} == {(0, 1, 2, 3), (4, 5, 6, 7)}
    assert not any(map(len, [f, e, v]))


@pytest.mark.parametrize("alpha", [-1., np.inf, np.nan])
def test_invalid_alpha(alpha):
    with pytest.raises(ValueError, match="Alpha"):
        AlphaShape3D(TETRA).get_shape(alpha)


@pytest.mark.parametrize("sites,message", [
    (TETRA[:3], "at least four"),
    (np.vstack([TETRA, TETRA[0]]), "Duplicate"),
    ([[0, 0, 0], [1, 0, 0], [0, 1, 0], [2, 1, 0]], "coplanar"),
    (np.vstack([TETRA, [0, 0, np.inf]]), "finite"),
])
def test_invalid_sites(sites, message):
    with pytest.raises(ValueError, match=message):
        AlphaShape3D(sites)


def test_shared_tetrahedron_facet_is_not_an_exterior_boundary():
    sites = np.vstack([TETRA, [0., 0., -1.]])
    c, b, _, _, _ = AlphaShape3D(sites).get_shape(2.)
    assert c.shape == (2, 4) and b.shape == (6, 3)
    assert not np.any(np.all(np.sort(b, axis=1) == [0, 1, 2], axis=1))
