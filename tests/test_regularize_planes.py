"""校验原生平行、正交、共面及对称轴关系正规化。"""

import numpy as np
import pytest

from sindre_cgal.shape_regularization import regularize_planes


def _samples(normal, z, count=5):
    normal = np.asarray(normal, dtype=float)
    normal /= np.linalg.norm(normal)
    axis = np.eye(3)[np.argmin(np.abs(normal))]
    u = np.cross(normal, axis)
    u /= np.linalg.norm(u)
    w = np.cross(normal, u)
    return np.array([z * normal + 0.2 * i * u + 0.2 * j * w for i in range(-count, count + 1) for j in range(-2, 3)])


def _arrange(equations):
    pp = [_samples(n, -d / np.linalg.norm(n)) for n, d in zip(equations[:, :3], equations[:, 3])]
    return np.vstack(pp), np.repeat(np.arange(len(equations)), [len(p) for p in pp])


def test_parallel_snap_and_preserve_sign_without_merging():
    q = np.array([[0, 0, 1, 0], [-0.035, 0, -1, 0.2]], dtype=float)
    pts, labels = _arrange(q)
    keep = q.copy(), pts.copy(), labels.copy()
    out = regularize_planes(pts, q, labels, orthogonal=False, coplanar=False)
    assert out.shape == (2, 4) and out.dtype == np.float64
    np.testing.assert_allclose(np.linalg.norm(out[:, :3], axis=1), 1.0, atol=1.0e-13)
    np.testing.assert_allclose(np.cross(out[0, :3], out[1, :3]), 0.0, atol=1.0e-13)
    assert np.all((q[:, :3] * out[:, :3]).sum(1) > 0)
    assert abs(out[1, 3] + out[0, 3]) > 0.19
    for a, b in zip((q, pts, labels), keep):
        np.testing.assert_array_equal(a, b)


def test_orthogonality_threshold():
    q = np.array([[0.0, 0, 1, 0], [1.0, 0.01, 0.04, -0.8]])
    pts, labels = _arrange(q)
    yes = regularize_planes(pts, q, labels, parallel=False, coplanar=False, orthogonal=True, symmetry_axis=[0, 0, 1], max_angle=8)
    no = regularize_planes(pts, q, labels, parallel=False, coplanar=False, orthogonal=True, symmetry_axis=[0, 0, 1], max_angle=0.5)
    assert abs(yes[0, :3] @ yes[1, :3]) < 1e-13
    assert abs(no[0, :3] @ no[1, :3]) > 0.03


def test_coplanarity_threshold_and_weight_by_support():
    q = np.array([[0.0, 0, 1, 0], [0.0, 0, 1, -0.03]])
    left = _samples(q[0, :3], 0, count=3)
    right = _samples(q[1, :3], 0.03, count=1)
    points = np.vstack([left, right])
    labels = np.repeat([0, 1], [len(left), len(right)])
    yes = regularize_planes(points, q, labels, orthogonal=False, max_offset=0.05)
    no = regularize_planes(points, q, labels, orthogonal=False, max_offset=0.01)
    weighted = 0.03 * len(right) / (len(left) + len(right))
    np.testing.assert_allclose(yes[:, 3], [-weighted, -weighted], atol=1e-13)
    np.testing.assert_allclose(no[:, 3], q[:, 3], atol=1e-13)


def test_custom_symmetry_axis_normalization():
    q = np.array([[1.0, 0.03, 0, -1e-2]])
    points, labels = _arrange(q)
    out = regularize_planes(points, q, labels, parallel=False, orthogonal=False, coplanar=False, symmetry_axis=[7, 0, 0])
    np.testing.assert_allclose(out[0, :3], [1, 0, 0], atol=1e-13)


def test_ignore_unassigned_points_and_normalize_scaled_inputs():
    q = np.array([[0.04, 0, 1, 0], [0, 0, 1, -0.2]])
    points, labels = _arrange(q)
    ref = regularize_planes(points, q, labels, coplanar=False)
    out = regularize_planes(np.vstack([points, [[1e300, -1e300, 1e300]]]), q * np.array([[1e5], [1e-12]]), np.append(labels, -1), coplanar=False)
    np.testing.assert_allclose(out, ref, atol=1e-13)


@pytest.mark.parametrize(
    "case,msg",
    [
        ("missing", "at least one"),
        ("outside", "out of range"),
        ("below", "out of range"),
        ("uint_wrap", "out of range"),
        ("float", "integer"),
        ("nonfinite", "finite"),
        ("null_plane", "nonzero"),
        ("invalid_dimension", "Expected"),
    ],
)
def test_invalid_input_arrays(case, msg):
    q = np.array([[0.0, 0, 1, 0], [0.0, 0, 1, -0.2]])
    points, labels = _arrange(q)
    if case == "missing":
        labels[labels == 1] = -1
    if case == "outside":
        labels[0] = 2
    if case == "below":
        labels[0] = -2
    if case == "uint_wrap":
        labels = labels.astype(np.uint64)
        labels[0] = 2**64 - 1
    if case == "float":
        labels = labels.astype(float)
    if case == "nonfinite":
        points[0, 0] = np.inf
    if case == "null_plane":
        q[0, :3] = 0
    if case == "invalid_dimension":
        points = points[:, :2]
    with pytest.raises(ValueError, match=msg):
        regularize_planes(points, q, labels)


@pytest.mark.parametrize(
    "opts,msg",
    [
        ({"max_angle": 0}, "angle"),
        ({"max_angle": 45}, "angle"),
        ({"max_offset": -1}, "offset"),
        ({"max_offset": np.inf}, "offset"),
        ({"symmetry_axis": [1, 0]}, "axis"),
        ({"symmetry_axis": [0, 0, 0]}, "axis"),
        ({"symmetry_axis": [0, 0, np.nan]}, "axis"),
        ({"parallel": False, "coplanar": True}, "clustering"),
        ({"orthogonal": True}, "symmetry axis"),
    ],
)
def test_invalid_options(opts, msg):
    q = np.array([[0.0, 0, 1, 0], [0.0, 0, 1, -0.2]])
    points, labels = _arrange(q)
    with pytest.raises(ValueError, match=msg):
        regularize_planes(points, q, labels, **opts)
