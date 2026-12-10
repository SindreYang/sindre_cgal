import itertools
import math

import numpy as np
import pytest

from sindre_cgal.high_dimensional_geometry import get_delaunay_triangulation


def check_neighbors(cells, adj, hull):
    actual_hull = []
    for i, cell in enumerate(cells):
        for j, n in enumerate(adj[i]):
            f = set(np.delete(cell, j))
            if n < 0:
                actual_hull.append(tuple(sorted(f)))
            else:
                assert n != i
                assert len(f.intersection(cells[n])) == len(f)
                opposite = next(jj for jj, vertex in enumerate(cells[n]) if vertex not in f)
                assert adj[n, opposite] == i
    assert sorted(actual_hull) == sorted(map(tuple, np.sort(hull, axis=-1)))


@pytest.mark.parametrize("dim", [4, 5, 6, 7, 8])
def test_single_oriented_simplex_and_duplicates(dim):
    p = np.vstack([np.zeros(dim), np.eye(dim)])
    p = np.vstack([p, p[[1, 0, 2]]])
    c, n, h, r = get_delaunay_triangulation(p)
    assert c.shape == (1, dim+1)
    assert np.linalg.det(p[c[0, 1:]] - p[c[0, 0]]) == pytest.approx(1)
    assert n.shape == c.shape and np.all(n == -1)
    assert h.shape == (dim+1, dim)
    np.testing.assert_array_equal(r, [*range(dim+1),1,0,2])
    check_neighbors(c, n, h)
    # 正向边界 facet 的有向法向面须使其余单纯形点处于内部。
    for f in h:
        interior = next(i for i in c[0] if i not in f)
        order = [*f, interior]
        det = np.linalg.det(p[order[1:]] - p[order[0]])
        assert det == pytest.approx((-1)**dim)


@pytest.mark.parametrize("dim", [4, 5])
def test_hypercube_measure_and_reciprocal_adjacency(dim):
    p = np.asarray(list(itertools.product([0., 1.], repeat=dim)))
    c, n, h, _ = get_delaunay_triangulation(p)
    points = p[c]
    signed = np.linalg.det(points[:, 1:] - points[:, :1])
    assert np.all(signed>0)
    assert np.sum(signed) / math.factorial(dim) == pytest.approx(1)
    for f in p[h]:
        assert any(np.all(f[:, j] == 0.) or np.all(f[:, j] == 1.) for j in range(dim))
    check_neighbors(c, n, h)


def test_empty_circumspheres_random_4d():
    p = np.random.default_rng(1234).uniform(-1,1,(24,4))
    c, n, h, _ = get_delaunay_triangulation(p)
    for cell in p[c]:
        u = cell[1:] - cell[0]
        center = np.linalg.solve(2*u, np.sum(u*u, axis=-1))
        sqr = np.dot(center,center)
        assert np.min(np.sum((p-cell[0]-center)**2,axis=1)) >= sqr-1e-7
    check_neighbors(c, n, h)


@pytest.mark.parametrize("p", [np.ones((5,4)), np.zeros((5,3)), np.zeros((4,4)), np.zeros((11,9)), np.full((6,4),np.nan)])
def test_invalid_or_rank_deficient(p):
    with pytest.raises(ValueError):
        get_delaunay_triangulation(p)
