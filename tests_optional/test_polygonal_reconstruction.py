"""真实 MIP 有效结果及输入拒绝；仅供隔离 solver 试跑。"""

from collections import Counter
from importlib.util import find_spec

import numpy as np
import pytest

from compas_cgal import polygonal_reconstruction as reconstruction
from compas_cgal.polygonal_reconstruction import reconstruct_polygonal_surface as reconstruct

requires_glpk = pytest.mark.skipif(
    find_spec("compas_cgal._polygonal_reconstruction") is None,
    reason="CGAL GLPK reconstruction intentionally disabled for default builds",
)


def cube_samples():
    grid = np.asarray([(x, y) for x in np.linspace(.1, .9, 9) for y in np.linspace(.1, .9, 9)])
    p, n, ids = [], [], []
    for axis in range(3):
        others = [j for j in range(3) if j != axis]
        for side in (0, 1):
            patch = np.zeros((len(grid), 3))
            patch[:, axis] = side
            patch[:, others] = grid
            normals = np.zeros_like(patch)
            normals[:, axis] = 2*side-1
            p.extend(patch)
            n.extend(normals)
            ids.extend([100+axis*10+side]*len(grid))
    return np.asarray(p), np.asarray(n), np.asarray(ids)


def verify_closed(vertices, starts, indices):
    assert starts[0] == 0 and starts[-1] == len(indices)
    assert np.all(np.diff(starts) >= 3)
    assert np.isfinite(vertices).all()
    assert (0 <= indices).all() and (indices < len(vertices)).all()
    edges = Counter()
    for beg, end in zip(starts[:-1], starts[1:]):
        f = indices[beg:end]
        edges.update(tuple(sorted((a, b))) for a, b in zip(f, np.roll(f, -1)))
    assert set(edges.values()) == {2}
    return len(edges)


@requires_glpk
def test_cube():
    v, o, f = reconstruct(*cube_samples())
    assert v.shape == (8, 3)
    assert len(o) == 7
    assert verify_closed(v, o, f) == 12
    assert np.all(np.diff(o) == 4)
    np.testing.assert_allclose(v.min(axis=0), [0, 0, 0], atol=1e-8)
    np.testing.assert_allclose(v.max(axis=0), [1, 1, 1], atol=1e-8)


@requires_glpk
def test_unassigned_sample_is_not_part_of_geometry():
    p, n, ids = cube_samples()
    p = np.vstack([p, [1e60, 0, 0]])
    n = np.vstack([n, [0, 0, 0]])
    v, o, f = reconstruct(p, n, np.r_[ids, -1])
    assert verify_closed(v, o, f) == 12
    np.testing.assert_allclose(v.max(axis=0), [1, 1, 1], atol=1e-8)


@requires_glpk
@pytest.mark.parametrize("option", ["label", "float_label", "overflow_label", "flat", "zero_normal", "line"])
def test_invalid(option):
    p, n, ids = cube_samples()
    if option == "label":
        ids[0] = -2
    elif option == "float_label":
        ids = ids.astype(float)
    elif option == "overflow_label":
        ids[0] = 1 << 36
    elif option == "flat":
        p[:, 2] = 0
    elif option == "zero_normal":
        n[0] = 0
    elif option == "line":
        p[ids == ids[0], 1] = 0
    with pytest.raises(ValueError):
        reconstruct(p, n, ids)

@pytest.mark.parametrize("value", [0, -1, 601, float("inf"), float("nan"), "1", True])
def test_invalid_budget(value):
    with pytest.raises(ValueError, match="timeout_seconds"):
        reconstruct(*cube_samples(), timeout_seconds=value)


@requires_glpk
def test_real_timeout_then_next_solve():
    with pytest.raises(reconstruction.PolygonalReconstructionTimeout, match="timed out"):
        reconstruct(*cube_samples(), timeout_seconds=.001)
    v, o, f = reconstruct(*cube_samples(), timeout_seconds=10)
    assert verify_closed(v, o, f) == 12


@requires_glpk
def test_nonzero_worker_exit_ignores_partial_result(monkeypatch):
    from pathlib import Path
    from subprocess import CompletedProcess

    def partial_worker(args, **options):
        Path(args[-2]).write_bytes(b"partial result")
        return CompletedProcess(args, returncode=-11)

    monkeypatch.setattr(reconstruction.subprocess, "run", partial_worker)
    with pytest.raises(reconstruction.PolygonalReconstructionError, match="exit code -11"):
        reconstruct(*cube_samples())


def test_disabled_build_error(monkeypatch):
    monkeypatch.setattr(reconstruction, "find_spec", lambda _: None)
    with pytest.raises(ImportError, match="opt-in GLPK"):
        reconstruct(*cube_samples())


@requires_glpk
def test_no_closed_reconstruction_is_native_failure():
    points, normals, labels = cube_samples()
    four_open_sides = labels < 120
    with pytest.raises(reconstruction.PolygonalReconstructionError, match="nonempty closed"):
        reconstruct(points[four_open_sides], normals[four_open_sides], labels[four_open_sides])
