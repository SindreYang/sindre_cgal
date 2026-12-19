import numpy as np
import pytest

from sindre_cgal import point_generators as pg
from sindre_cgal import simplex_sampling as sampling


@pytest.mark.parametrize("dim,domain", [
    (2, "disc"), (2, "circle"), (2, "square"), (2, "square_boundary"),
    (3, "cube"), (3, "ball"), (3, "sphere"),
    (5, "cube"), (5, "ball"), (5, "sphere"),
])
def test_native_random_domain_with_seed(dim, domain):
    p = pg.get_random_points(160, dimension=dim, domain=domain, size=2., seed=23)
    assert p.shape == (160, dim)
    np.testing.assert_array_equal(
        p, pg.get_random_points(160, dimension=dim, domain=domain, size=2., seed=23)
    )
    if domain in ("sphere", "circle"):
        np.testing.assert_allclose(np.linalg.norm(p, axis=1), 2.)
    elif domain == "square_boundary":
        np.testing.assert_allclose(abs(p).max(axis=1), 2.)
    elif domain in ("ball", "disc"):
        assert np.linalg.norm(p, axis=1).max() <= 2
    else:
        assert abs(p).max() <= 2


@pytest.mark.parametrize("dim", [2, 3, 6])
def test_regular_native_grid(dim):
    result = pg.get_regular_grid(2**dim, dimension=dim, half_extent=2)
    assert result.shape == (2**dim, dim)
    assert set(result.flatten()) == {-2., 2.}
    assert len(np.unique(result, axis=0)) == 2**dim
    np.testing.assert_array_equal(pg.get_regular_grid(1, dimension=dim), -np.ones((1, dim)))


@pytest.mark.parametrize("dim,regular", [(2, False), (2, True), (3, False)])
def test_native_segment_two_and_three_dimensions(dim, regular):
    endpoints = np.stack([np.zeros(dim), np.arange(dim) + 1.])
    p = pg.get_segment_points(endpoints, 60, regular=regular, seed=9)
    t = p[:, 0]
    np.testing.assert_allclose(p, t[:, None] * endpoints[1])
    assert np.min(t) >= 0 and np.max(t) <= 1
    if regular:
        np.testing.assert_allclose(t, np.linspace(0., 1., 60))


@pytest.mark.parametrize("mode", ["convex", "simple", "disc_hull"])
def test_native_random_polygon(mode):
    p = pg.get_random_polygon(40, mode=mode, radius=2., seed=10)
    assert p.shape[1] == 2
    assert 3 <= len(p) <= 40
    assert np.abs(p).max() <= 2 + 1e-12
    assert .5 * (p[:, 0] @ np.roll(p[:, 1], -1) - p[:, 1] @ np.roll(p[:, 0], -1)) > 0


def test_perturb_selection_and_collinear_native():
    q = np.array([[0., 0.], [1., 2.], [3., 6.]])
    p = pg.get_perturbed_points(q, .2, .4, seed=3)
    assert np.any(p != q)
    assert np.all(abs(p - q) < [0.2, 0.4])
    sampled, ids = pg.get_random_selection(q, 11, seed=10)
    np.testing.assert_array_equal(sampled, q[ids])
    assert len(ids) == 11
    line = pg.get_random_collinear_points(q, 120, seed=11)
    np.testing.assert_allclose(line[:, 1], 2 * line[:, 0])


def test_triangle_soup_area_and_graph_length_without_global_rng():
    # 2D 转到不相连的 XY 三角汤，第二块面积为第一块的 4 倍。
    p = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [3, 0, 0], [5, 0, 0], [3, 2, 0]]
    s = sampling.sample_triangle_soup(p, [[0, 1, 2], [3, 4, 5]], 1500, seed=13)
    assert np.all(s[:, 2] == 0)
    assert .75 < (s[:, 0] > 2).mean() < .85
    g = sampling.sample_graph_edges(p, [[0, 1], [3, 4]], 1500, seed=13)
    assert np.all(g[:, 1:] == 0)
    assert .62 < (g[:, 0] > 2).mean() < .72


def test_tetrahedral_sampler_excludes_shared_internal_facet():
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]], dtype=float)
    cells = np.array([[0, 1, 2, 3], [0, 1, 2, 4]])
    s = sampling.sample_tetrahedral_mesh_boundary(v, cells, 700, seed=11)
    # 排除 z=0 的内部面；每个输出仍在 x=0、y=0 或 x+y+|z|=1 的外平面。
    assert not np.any(abs(s[:, 2]) < 1e-12)
    x, y, z = s.T
    assert np.all(np.isclose(x, 0) | np.isclose(y, 0) | np.isclose(x + y + abs(z), 1))
    with pytest.raises(ValueError, match="repeated"):
        sampling.sample_tetrahedral_mesh_boundary(v, [cells[0], cells[0]], 1)
