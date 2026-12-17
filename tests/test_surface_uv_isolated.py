import numpy as np
import pytest

from sindre_cgal import _surface_uv
from sindre_cgal.isolation import RemoteAlgorithmError
from sindre_cgal.parameterization import get_orbifold_shortest_seam
from sindre_cgal.parameterization import parameterize_disk
from sindre_cgal.parameterization import parameterize_orbifold


_DISK = (
    np.array([[0., 0., 0.], [1.5, 0., 0.], [1., 1., .15], [0., 1.25, 0.], [.7, .42, .32]]),
    np.array([[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]], dtype=np.int32),
)


def _octahedron(asymmetric=False):
    vertices = np.array([[1., 0., 0.], [0., 1., 0.], [-1., 0., 0.], [0., -1., 0.], [0., 0., 1.], [0., 0., -1.]])
    if asymmetric:
        vertices[[0, 2, 4, 5]] *= np.array([.1, 3., 3., 3.])[:, None]
    faces = [[p, a, b] for i in range(4) for p, a, b in ((4, i, (i + 1) % 4), (5, (i + 1) % 4, i))]
    return vertices, np.asarray(faces, dtype=np.int32)


def _area_error(mesh, chart):
    vertices, faces = mesh
    delta = vertices[faces[:, 1:]] - vertices[faces[:, :1]]
    a3 = np.linalg.norm(np.cross(delta[:, 0], delta[:, 1]), axis=1)
    duv = chart[faces[:, 1:]] - chart[faces[:, :1]]
    a2 = duv[:, 0, 0] * duv[:, 1, 1] - duv[:, 0, 1] * duv[:, 1, 0]
    assert np.all(a2 > 0)
    return np.abs(a3/a3.sum() - a2/a2.sum()).sum()


def test_iterative_authalic_native_best_round_and_normalized_distortion(capfd):
    v, f = (rows.copy() for rows in _DISK)
    initial, first, error1 = parameterize_disk(
        (v, f), method="iterative_authalic", authalic_iterations=1, return_diagnostics=True,
    )
    chart, best, error = parameterize_disk(
        (v, f), method="iterative_authalic", authalic_iterations=4, return_diagnostics=True,
    )
    assert np.isfinite(chart).all() and chart.shape == (len(v), 2)
    assert first == 0 and 0 <= best < 4
    assert error1 == pytest.approx(_area_error((v, f), initial), abs=1e-11)
    assert error == pytest.approx(_area_error((v, f), chart), abs=1e-11)
    assert error <= error1 + 1e-12
    np.testing.assert_array_equal(v, _DISK[0])
    np.testing.assert_array_equal(f, _DISK[1])
    assert capfd.readouterr() == ("", "")


def test_iterative_authalic_validation_failure_and_existing_default():
    expected = parameterize_disk(_DISK)
    for steps in [0, -1, 257, 1.5, True]:
        with pytest.raises(ValueError, match="authalic_iterations"):
            parameterize_disk(_DISK, method="iterative_authalic", authalic_iterations=steps)
    with pytest.raises(ValueError, match="arc-length circle"):
        parameterize_disk(_DISK, method="iterative_authalic", boundary="square_uniform")
    with pytest.raises(ValueError, match="iterative_authalic"):
        parameterize_disk(_DISK, method="authalic", authalic_iterations=2)
    with pytest.raises(RemoteAlgorithmError, match="connected disk") as failure:
        parameterize_disk(_octahedron(), method="iterative_authalic", authalic_iterations=1)
    assert failure.value.remote_type == "builtins.ValueError"
    np.testing.assert_array_equal(parameterize_disk(_DISK), expected)


def test_orbifold_shortest_segments_use_edge_lengths_and_preserve_original_rows(capfd):
    mesh = _octahedron(asymmetric=True)
    path = get_orbifold_shortest_seam(mesh, [1, 3, 2])
    np.testing.assert_array_equal(path, [1, 0, 3, 2])
    with pytest.raises(RemoteAlgorithmError, match="shortest segments intersect"):
        get_orbifold_shortest_seam(mesh, [0, 1, 3])
    with pytest.raises(ValueError, match="distinct"):
        get_orbifold_shortest_seam(mesh, [1, 1, 3])
    with pytest.raises(RemoteAlgorithmError, match="sphere|genus-zero"):
        get_orbifold_shortest_seam(_DISK, [0, 1, 2])
    assert capfd.readouterr() == ("", "")


def test_orbifold_explicit_and_automatic_start_share_the_same_chart():
    mesh = _octahedron()
    cones = [0, 1, 2]
    explicit = parameterize_orbifold(mesh, cones, cones)
    automatic = parameterize_orbifold(mesh, cones, None)
    np.testing.assert_allclose(explicit[0], automatic[0], atol=1e-12)
    np.testing.assert_array_equal(explicit[1], automatic[1])
    np.testing.assert_array_equal(explicit[2], automatic[2])
    with pytest.raises(ValueError, match="automatic seam"):
        parameterize_orbifold(mesh, cones, cones, timeout=30.)


def test_noisy_native_entrypoints_refuse_main_python_process():
    with pytest.raises(RuntimeError, match="one-off worker"):
        _surface_uv._parameterize_iterative_authalic(*_DISK, 1)
    with pytest.raises(RuntimeError, match="one-off worker"):
        _surface_uv._get_orbifold_shortest_seam(*_octahedron(), np.array([0, 1, 2], dtype=np.int32))
