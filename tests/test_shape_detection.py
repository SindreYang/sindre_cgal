"""平面检测结果与原输入行号、距离和未分组标记对应。"""
import numpy as np
import pytest

from compas_cgal.shape_detection import detect_pointset_planes


def scene():
    x, y = np.meshgrid(np.arange(7.0), np.arange(6.0))
    x, y = x.ravel(), y.ravel()
    z = np.zeros_like(x)
    p = np.vstack([np.column_stack((x, y, z)), np.column_stack((z + 30, y, x)),
                   [[18., 18., 4.], [18.2, 18., 4.]]])
    n = np.vstack([np.tile([0., 0., 1.], (len(x), 1)), np.tile([1., 0., 0.], (len(x), 1)),
                   [[0., 0., 1.], [0., 0., 1.]]])
    return p, n


def test_two_planes_and_outliers_preserve_original_indexing():
    p, n = scene()
    ids = np.random.default_rng(32).permutation(len(p))
    points, normals = p[ids], n[ids] * 100
    before = points.copy()
    labels, planes = detect_pointset_planes(points, normals, max_distance=0.02, neighbors=8, min_region_size=20)
    assert labels.dtype == np.int32 and planes.shape == (2, 4)
    np.testing.assert_array_equal(points, before)
    np.testing.assert_allclose(np.linalg.norm(planes[:, :3], axis=1), 1)
    unpermuted = labels[np.argsort(ids)]
    assert len(set(unpermuted[:42])) == len(set(unpermuted[42:84])) == 1
    assert unpermuted[0] != unpermuted[42] and np.all(unpermuted[:84] >= 0)
    np.testing.assert_array_equal(unpermuted[84:], [-1, -1])
    for i, equation in enumerate(planes):
        np.testing.assert_allclose(points[labels == i] @ equation[:3] + equation[3], 0, atol=1e-10)


def test_larger_than_the_cloud_minimum_returns_no_planes():
    p, n = scene()
    labels, planes = detect_pointset_planes(p, n, max_distance=0.01, min_region_size=len(p) + 1)
    assert (labels == -1).all()
    assert planes.shape == (0, 4)


@pytest.mark.parametrize("kwargs", [
    {"neighbors": 2}, {"neighbors": True}, {"min_region_size": 5.5}, {"min_region_size": 2**31},
    {"max_distance": -1}, {"max_distance": np.inf}, {"max_angle": 91}, {"max_angle": np.nan},
])
def test_rejects_invalid_parameters(kwargs):
    p, n = scene()
    with pytest.raises((TypeError, ValueError)):
        detect_pointset_planes(p, n, **({"max_distance": 0.01} | kwargs))


@pytest.mark.parametrize("bad", ["shape", "duplicate", "zero", "nonfinite"])
def test_rejects_invalid_data(bad):
    p, n = scene()
    if bad == "shape":
        n = n[:-1]
    elif bad == "duplicate":
        p[1] = p[0]
    elif bad == "zero":
        n[0] = 0
    else:
        p[0, 2] = np.nan
    with pytest.raises(ValueError):
        detect_pointset_planes(p, n, max_distance=0.01)
