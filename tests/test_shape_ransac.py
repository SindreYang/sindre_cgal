"""CGAL Efficient RANSAC 原始行序、重现性和五类解析基元拟合。"""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from sindre_cgal.shape_ransac import (
    ConeModel,
    CylinderModel,
    PlaneModel,
    SphereModel,
    TorusModel,
    detect_pointset_shapes_ransac,
)


CENTER = np.array([1.1, -2.3, 0.7])
AZ = np.array([0, 0, 1.0])


def cartesian_grid(u, v):
    return np.meshgrid(u, v, indexing="ij")


def primitive(name):
    if name == "plane":
        x, y = cartesian_grid(np.linspace(-1, 1, 15), np.linspace(-1, 1, 16))
        pts = np.column_stack([x.ravel(), y.ravel(), np.full(x.size, 2.0)])
        return pts, np.tile(AZ, (len(pts), 1))

    u, v = cartesian_grid(np.linspace(0, 2 * np.pi, 50, endpoint=False), np.linspace(0.15, np.pi - 0.15, 19))
    rad = np.column_stack((np.cos(u.ravel()), np.sin(u.ravel()), np.zeros(u.size)))
    v = v.ravel()
    if name == "sphere":
        n = np.sin(v)[:, None] * rad + np.cos(v)[:, None] * AZ
        return CENTER + 1.2 * n, n
    if name == "cylinder":
        return CENTER + 1.2 * rad + v[:, None] * AZ, rad
    if name == "cone":
        angle = 0.47
        points = CENTER + v[:, None] * (AZ + np.tan(angle) * rad)
        return points, np.cos(angle) * rad - np.sin(angle) * AZ
    if name == "torus":
        u, v = cartesian_grid(np.linspace(0, 2 * np.pi, 48, endpoint=False), np.linspace(0, 2 * np.pi, 18, endpoint=False))
        rad = np.column_stack((np.cos(u.ravel()), np.sin(u.ravel()), np.zeros(u.size)))
        n = np.cos(v.ravel())[:, None] * rad + np.sin(v.ravel())[:, None] * AZ
        return CENTER + 2 * rad + 0.55 * n, n
    raise AssertionError(name)


@pytest.mark.parametrize(
    "name,kind",
    [
        ("plane", PlaneModel),
        ("sphere", SphereModel),
        ("cylinder", CylinderModel),
        ("cone", ConeModel),
        ("torus", TorusModel),
    ],
)
def test_five_native_models(name, kind):
    p, n = primitive(name)
    labels, m = detect_pointset_shapes_ransac(
        p,
        n,
        models=name,
        epsilon=0.001,
        cluster_epsilon=0.65,
        min_points=70,
        seed=17,
    )
    assert len(m) == 1 and isinstance(m[0], kind)
    assert labels.dtype == np.int32
    np.testing.assert_array_equal(labels, np.zeros(len(p), dtype=int))
    m = m[0]
    if name == "plane":
        np.testing.assert_allclose(p @ m.normal + m.offset, 0, atol=1e-12)
        assert abs(m.normal @ AZ) == pytest.approx(1)
    elif name == "sphere":
        np.testing.assert_allclose(m.center, CENTER, atol=2e-8)
        assert m.radius == pytest.approx(1.2, abs=2e-8)
    elif name == "cylinder":
        assert abs(m.axis_direction @ AZ) == pytest.approx(1, abs=2e-8)
        np.testing.assert_allclose(m.axis_point[:2], CENTER[:2], atol=2e-8)
        assert m.radius == pytest.approx(1.2, abs=2e-8)
    elif name == "cone":
        assert m.axis_direction @ AZ == pytest.approx(1, abs=2e-8)
        np.testing.assert_allclose(m.apex, CENTER, atol=2e-8)
        assert m.half_angle == pytest.approx(0.47, abs=2e-8)
    elif name == "torus":
        assert abs(m.axis_direction @ AZ) == pytest.approx(1, abs=2e-8)
        np.testing.assert_allclose(m.center, CENTER, atol=2e-8)
        assert m.major_radius == pytest.approx(2, abs=2e-8)
        assert m.minor_radius == pytest.approx(0.55, abs=2e-8)


def test_reordered_rows_clusters_and_outliers():
    p, n = primitive("plane")
    p2, n2 = primitive("sphere")
    p2 += [9, 0, 0]
    rng = np.random.default_rng(811)
    # 独立于两个模型的稀疏离群点。
    out = rng.uniform(15, 21, size=(24, 3))
    all_p = np.vstack((p, p2, out))
    all_n = np.vstack((n, -5 * n2, np.tile(AZ, (len(out), 1))))
    order = rng.permutation(len(all_p))
    positions = all_p[order].copy()
    normals = all_n[order].copy()
    labels, models = detect_pointset_shapes_ransac(
        positions,
        normals,
        epsilon=0.001,
        cluster_epsilon=0.4,
        models=("plane", "sphere"),
        min_points=100,
        seed=103,
    )
    assert len(models) == 2
    restored = labels[np.argsort(order)]
    i = next(i for i, m in enumerate(models) if isinstance(m, PlaneModel))
    j = next(i for i, m in enumerate(models) if isinstance(m, SphereModel))
    np.testing.assert_array_equal(restored[: len(p)], i)
    np.testing.assert_array_equal(restored[len(p) : len(p) + len(p2)], j)
    np.testing.assert_array_equal(restored[-len(out) :], -1)
    np.testing.assert_array_equal(positions, all_p[order])
    np.testing.assert_array_equal(normals, all_n[order])


def test_singletons_cannot_form_a_plane_cluster():
    p, n = primitive("plane")
    labels, models = detect_pointset_shapes_ransac(
        p,
        n,
        epsilon=0.001,
        cluster_epsilon=0.005,
        models="plane",
        min_points=10,
        seed=22,
    )
    assert models == []
    np.testing.assert_array_equal(labels, -1)


def test_seed_repeats_for_concurrent_calls_and_scaled_coordinates():
    p, n = primitive("plane")
    p *= 1e-90
    options = dict(models="plane", epsilon=1e-93, cluster_epsilon=4e-91, seed=815)
    baseline = detect_pointset_shapes_ransac(p, n, **options)
    assert len(baseline[1]) == 1
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(lambda _: detect_pointset_shapes_ransac(p, n, **options), range(6)))
    for labels, model in results:
        np.testing.assert_array_equal(labels, baseline[0])
        np.testing.assert_array_equal(model[0].normal, baseline[1][0].normal)
        assert model[0].offset == baseline[1][0].offset


@pytest.mark.parametrize("size", [0, 1, 5])
def test_insufficient_samples(size):
    p, n = primitive("plane")
    labels, models = detect_pointset_shapes_ransac(p[:size], n[:size], epsilon=1, cluster_epsilon=1)
    assert models == []
    assert labels.shape == (size,)
    np.testing.assert_array_equal(labels, -1)


@pytest.mark.parametrize(
    "bad",
    [
        "zero_normal",
        "nonfinite",
        "duplicate",
        "unrepresentable_span",
        "count",
        "seed",
        "probability",
        "epsilon",
        "cluster",
        "normal_angle",
        "models",
        "model_repeated",
        "shape_mismatch",
    ],
)
def test_invalid_inputs(bad):
    p, n = primitive("plane")
    args = dict(epsilon=0.1, cluster_epsilon=0.1)
    if bad == "zero_normal":
        n[0] = 0
    if bad == "nonfinite":
        p[0, 0] = np.nan
    if bad == "duplicate":
        p[0] = p[1]
    if bad == "unrepresentable_span":
        p[0, 0], p[1, 0] = -1e308, 1e308
    if bad == "count":
        args["min_points"] = 9
    if bad == "seed":
        args["seed"] = -1
    if bad == "probability":
        args["probability"] = 0
    if bad == "epsilon":
        args["epsilon"] = -0.01
    if bad == "cluster":
        args["cluster_epsilon"] = 0
    if bad == "normal_angle":
        args["normal_angle"] = 100
    if bad == "models":
        args["models"] = "missing"
    if bad == "model_repeated":
        args["models"] = ["plane", "plane"]
    if bad == "shape_mismatch":
        n = n[1:]
    with pytest.raises(ValueError):
        detect_pointset_shapes_ransac(p, n, **args)
