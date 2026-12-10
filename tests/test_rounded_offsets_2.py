import numpy as np
import pytest

from compas_cgal.rounded_offsets_2 import approximated_disk_inset, approximated_disk_offset


SQUARE = np.array([[0.0, 0], [4.0, 0], [4.0, 4], [0.0, 4]])


def check_loop(loop):
    k, c = loop
    assert k.shape == (len(c),) and c.shape == (len(k), 7)
    assert set(k) <= {-1, 0, 1}
    assert np.isfinite(c[:, :4]).all()
    np.testing.assert_array_equal(c[:, 2:4], np.roll(c[:, :2], -1, axis=0))
    assert np.isnan(c[k == 0, 4:]).all()
    arc = c[k != 0]
    np.testing.assert_allclose(np.linalg.norm(arc[:, :2] - arc[:, 4:6], axis=1), arc[:, 6], atol=1e-10)
    np.testing.assert_allclose(np.linalg.norm(arc[:, 2:4] - arc[:, 4:6], axis=1), arc[:, 6], atol=1e-10)


def sample(loop):
    result = []
    for kind, c in zip(*loop):
        a, b, center, r = c[:2], c[2:4], c[4:6], c[6]
        if not kind:
            result.extend(np.linspace(a, b, 12))
        else:
            p = a - center
            q = b - center
            t1 = np.arctan2(p[1], p[0])
            t2 = np.arctan2(q[1], q[0])
            angle = (kind * (t2 - t1)) % (2 * np.pi)
            t = t1 + kind * np.linspace(0, angle, 22)
            result.extend(center + r * np.c_[np.cos(t), np.sin(t)])
    return np.array(result)


def distance_to_edges(query, polygon):
    a = polygon
    b = np.roll(polygon, -1, axis=0)
    ab = b - a
    p = query[:, None, :] - a
    fraction = np.sum(p * ab, axis=2) / np.sum(ab * ab, axis=1)
    return np.min(np.linalg.norm(p - np.clip(fraction, 0, 1)[..., None] * ab, axis=2), axis=1)


def test_square_offset_has_true_quarter_circles():
    result = approximated_disk_offset([SQUARE[::-1]], 1.0, error_bound=1e-5)
    assert len(result) == 1 and len(result[0]) == 1
    loop = result[0][0]
    check_loop(loop)
    k, c = loop
    assert np.count_nonzero(k == 0) == 4 and np.count_nonzero(k == 1) == 4
    np.testing.assert_array_equal(np.unique(c[k == 1, 4:6], axis=0), np.unique(SQUARE, axis=0))
    np.testing.assert_allclose(c[k == 1, 6], 1.0)
    p = sample(loop)
    np.testing.assert_allclose(p.min(axis=0), [-1, -1])
    np.testing.assert_allclose(p.max(axis=0), [5, 5])
    np.testing.assert_allclose(distance_to_edges(p, SQUARE), 1.0)


def test_hole_shrinks_and_eventually_disappears():
    outer = 2 * SQUARE
    hole = SQUARE + 2
    shape = approximated_disk_offset([outer, hole], 0.5, error_bound=1e-5)
    assert len(shape) == 1 and len(shape[0]) == 2
    check_loop(shape[0][0])
    check_loop(shape[0][1])
    h = sample(shape[0][1])
    np.testing.assert_allclose(h.min(axis=0), [2.5, 2.5])
    np.testing.assert_allclose(h.max(axis=0), [5.5, 5.5])
    assert len(approximated_disk_offset([outer, hole], 2.1, error_bound=1e-5)[0]) == 1


def test_square_inset_and_empty():
    out = approximated_disk_inset(SQUARE, 0.5, error_bound=1e-5)
    assert len(out) == len(out[0]) == 1
    check_loop(out[0][0])
    p = sample(out[0][0])
    np.testing.assert_allclose(p.min(axis=0), [0.5, 0.5])
    np.testing.assert_allclose(p.max(axis=0), [3.5, 3.5])
    np.testing.assert_allclose(distance_to_edges(p, SQUARE), 0.5)
    assert approximated_disk_inset(SQUARE, 2.1, error_bound=1e-5) == []


def test_neck_inset_splits_multiple_components():
    dumbbell = np.array([[0, 0], [3, 0], [3, 1.3], [7, 1.3], [7, 0], [10, 0], [10, 3], [7, 3], [7, 1.7], [3, 1.7], [3, 3], [0, 3]])
    out = approximated_disk_inset(dumbbell, 0.6, error_bound=1e-5)
    assert len(out) == 2 and all(len(c) == 1 for c in out)
    for [loop] in out:
        check_loop(loop)
        assert np.any(loop.kinds == -1)
        np.testing.assert_allclose(distance_to_edges(sample(loop), dumbbell), 0.6, atol=1e-8)
    p = sorted(sample(c[0])[:, 0].mean() for c in out)
    assert p[0] < 3.0 and p[1] > 7.0


@pytest.mark.parametrize("eps", [1e-2, 1e-5, 1e-8])
def test_nonorthogonal_offset_respects_approximation_budget(eps):
    p = np.array([[0.0, 0], [4.25, 0.3], [3.7, 2.4], [0.25, 4.4]])
    out = approximated_disk_offset([p], 0.7, error_bound=eps)
    check_loop(out[0][0])
    samples = sample(out[0][0])
    actual = distance_to_edges(samples, p)
    assert np.max(np.abs(actual - 0.7)) <= eps + 1e-10


@pytest.mark.parametrize("r,eps", [(0, 0.001), (1, 0), (1, 2), (1, 1e-30), (np.inf, 0.1), (1, np.nan)])
def test_invalid_numerical_bounds(r, eps):
    with pytest.raises(ValueError):
        approximated_disk_offset([SQUARE], r, error_bound=eps)


def test_unsafe_oblique_scale_requires_rescaling_not_integer_ub():
    ring = [[0, 0], [2**30, 1], [1, 3]]
    with pytest.raises(ValueError, match="rescale"):
        approximated_disk_offset([ring], 1, error_bound=1e-6)
