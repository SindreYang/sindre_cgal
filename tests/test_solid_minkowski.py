import numpy as np
import pytest

from sindre_cgal.solid_minkowski import get_minkowski_sum


def prism(polygon, triangles, depth=1., origin=(0., 0., 0.)):
    p = np.asarray(polygon, dtype=float)
    n = len(p)
    v = np.vstack([np.c_[p, np.zeros(n)], np.c_[p, np.full(n, depth)]]) + origin
    base = np.asarray(triangles)
    f = [*base[:, ::-1], *(base + n)]
    for i in range(n):
        j = (i + 1) % n
        f.extend([[i, j, j+n], [i, j+n, i+n]])
    return v, np.asarray(f)


def box(dx=1., dy=1., dz=1., origin=(0., 0., 0.)):
    return prism([(0, 0), (dx, 0), (dx, dy), (0, dy)], [(0, 1, 2), (0, 2, 3)], dz, origin)


def ell():
    return prism([(0, 0), (3, 0), (3, 1), (1, 1), (1, 3), (0, 3)],
                 [(0, 1, 3), (1, 2, 3), (0, 3, 5), (3, 4, 5)])


def volume(v, f):
    a, b, c = np.moveaxis((v - v[0])[f], 1, 0)
    return np.einsum('ij,ij->i', a, np.cross(b, c)).sum() / 6


@pytest.mark.parametrize("reverse", [False, True])
def test_sum_nonconvex_L_and_box_not_hull_or_union(reverse):
    a, b = ell(), box()
    v, f = get_minkowski_sum(*(b, a) if reverse else (a, b))
    np.testing.assert_allclose(v.min(axis=0), [0, 0, 0])
    np.testing.assert_allclose(v.max(axis=0), [4, 4, 2])
    assert volume(v, f) == pytest.approx(24)
    edges = np.stack([f, np.roll(f, -1, axis=1)], axis=-1).reshape(-1, 2)
    _, count = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    assert np.all(count == 2)
    assert np.any(np.all(v[:, :2] == [2, 2], axis=1))


def test_sum_box_offsets():
    a = box(1, 2, 3, (2.5, -10, 4))
    b = box(2, 4, .5, (-1, 4, .2))
    v, f = get_minkowski_sum(a, b)
    np.testing.assert_allclose(v.min(axis=0), [1.5, -6, 4.2])
    np.testing.assert_allclose(v.max(axis=0), [4.5, 0, 7.7])
    assert volume(v, f) == pytest.approx(63)


def test_sum_tetrahedra_scaling():
    v = np.vstack((np.zeros(3),np.eye(3)))
    f = np.array([[0,2,1], [0,1,3], [1,2,3], [2,0,3]])
    p, t = get_minkowski_sum((v, f), (v * 2, f))
    assert volume(p,t) == pytest.approx(27 / 6)


@pytest.mark.parametrize("alter", ["open", "inward", "isolated", "duplicate", "nonfinite"])
def test_invalid_inputs(alter):
    v, f = box()
    if alter == "open":
        f = f[:-1]
    elif alter == "inward":
        f = f[:, ::-1]
    elif alter == "isolated":
        v = np.vstack([v, [2, 2, 2]])
    elif alter == "duplicate":
        v = np.vstack([v, v[0]])
    else:
        v[0, 0] = np.nan
    with pytest.raises(ValueError):
        get_minkowski_sum((v, f), box())
