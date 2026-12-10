"""原生动态分区：凸体体积、共用面、外边界及支持片追溯。"""

from collections import Counter
from importlib.util import find_spec

import numpy as np
import pytest

from compas_cgal import kinetic_partition as api
from compas_cgal._kinetic_partition_worker import _check_partition
from compas_cgal.kinetic_partition import partition_planar_patches

requires_native = pytest.mark.skipif(
    find_spec("compas_cgal._kinetic_space_partition") is None,
    reason="isolated experimental KSP is disabled by default",
)


def check_partition(result):
    v, flat, off, adj, source, initial, centers, volumes = result
    assert len(v) > 0 and len(centers) > 0 and v.dtype == np.float64
    assert initial.dtype == bool and len(initial) == len(source) == len(adj)
    assert flat.dtype == off.dtype == adj.dtype == source.dtype == np.int32
    assert np.isfinite(v).all() and np.isfinite(centers).all() and np.isfinite(volumes).all()
    assert (volumes > 0).all() and len(centers) == len(volumes)
    assert len(off) == len(adj) + 1 and off[0] == 0 and off[-1] == len(flat)
    assert np.all(np.diff(off) >= 3) and np.unique(flat).tolist() == list(range(len(v)))
    assert np.all((adj[:, 0] >= 0) & (adj[:, 0] < len(centers))) and np.all((adj[:, 1] >= -1) & (adj[:, 1] < len(centers)))
    assert np.all(adj[:, 0] != adj[:, 1])
    occurrence = [Counter() for _ in centers]
    direct = np.zeros(len(centers))
    for i, (a, b) in enumerate(adj):
        ring = flat[off[i] : off[i + 1]]
        assert len(np.unique(ring)) == len(ring)
        idx = [(min(left, right), max(left, right)) for left, right in zip(ring, np.roll(ring, -1))]
        occurrence[a].update(idx)
        if b >= 0:
            occurrence[b].update(idx)
        p = v[ring]

        def fan_volume(c):
            return np.linalg.det(np.stack([p[:-2] * 0 + p[0] - c, p[1:-1] - c, p[2:] - c], axis=1)).sum() / 6.0

        t = fan_volume(centers[a])
        assert t > 0
        direct[a] += t
        if b >= 0:
            t = -fan_volume(centers[b])
            assert t > 0
            direct[b] += t
    for regular in occurrence:
        assert set(regular.values()) == {2}
    np.testing.assert_allclose(volumes, direct, rtol=1e-10, atol=1e-12)


def _skewed():
    return np.array([[0.0, 0.0, 0.0], [0.8, 0.4, 0.1], [0.78, 0.54, 0.9], [-0.02, 0.14, 0.8]])


@requires_native
def test_supported_skewed_bisector_partitions_axis_aligned_box():
    points = _skewed()
    copy = points.copy()
    out = partition_planar_patches(points, [[0, 1, 2, 3]], bbox_dilation=1.25)
    check_partition(out)
    assert len(out.cell_volumes) == 2
    np.testing.assert_allclose(out.cell_volumes, [np.prod(np.ptp(points, axis=0)) * 1.25**3 / 2] * 2, atol=2e-11)
    assert set(out.face_sources) == {-1, -2, -3, -4, -5, -6, 0}
    assert np.all((out.face_sources == 0) == (out.face_cells[:, 1] >= 0))
    assert np.any(out.initial_faces[out.face_sources == 0])
    np.testing.assert_array_equal(points, copy)


@requires_native
def test_typed_native_failure_is_forwarded_without_output(tmp_path, monkeypatch):
    import json
    from pathlib import Path
    from subprocess import CompletedProcess

    from compas_cgal import _kinetic_space_partition as native
    from compas_cgal._kinetic_partition_worker import main

    def injected_failure(*args, **kwargs):
        # 注入已转换的异常，不运行已知不安全的几何。
        raise native.InvalidTopology("internal face rejected")

    def in_process_protocol(args, **kwargs):
        code = main(args[-3], args[-2], args[-1])
        assert code == 2 and not Path(args[-2]).exists()
        assert json.loads(Path(args[-1]).read_text())["kind"] == "topology"
        return CompletedProcess(args, returncode=code)

    monkeypatch.setattr(api.tempfile, "tempdir", str(tmp_path))
    monkeypatch.setattr(native, "partition", injected_failure)
    monkeypatch.setattr(api.subprocess, "run", in_process_protocol)
    with pytest.raises(api.KineticPartitionInvalidTopology, match="internal face rejected"):
        partition_planar_patches(_skewed(), [[0, 1, 2, 3]])
    assert not list(tmp_path.iterdir())


@requires_native
def test_timeout_and_cleanup(tmp_path, monkeypatch):
    monkeypatch.setattr(api.tempfile, "tempdir", str(tmp_path))
    with pytest.raises(api.KineticPartitionTimeout):
        partition_planar_patches(_skewed(), [[0, 1, 2, 3]], timeout_seconds=0.001)
    assert not list(tmp_path.iterdir())


@requires_native
def test_stale_partial_result_cannot_be_returned(monkeypatch):
    from pathlib import Path
    from subprocess import CompletedProcess

    def exit_with_partial(args, **kwargs):
        Path(args[-2]).write_bytes(b"invalid partial geometry")
        return CompletedProcess(args, returncode=1)

    monkeypatch.setattr(api.subprocess, "run", exit_with_partial)
    with pytest.raises(api.KineticPartitionError, match="exit code 1.*no geometry"):
        partition_planar_patches(_skewed(), [[0, 1, 2, 3]])


@requires_native
def test_bad_materialized_volume_and_facet_are_rejected():
    points = _skewed()
    result = partition_planar_patches(points, [[0, 1, 2, 3]], bbox_dilation=1.25)
    changed_volumes = result.cell_volumes.copy()
    changed_volumes[0] *= 1.1
    with pytest.raises(RuntimeError, match="volume"):
        _check_partition(result._replace(cell_volumes=changed_volumes), points, 1, 1.25)
    ring = result.face_indices.copy()
    start, end = result.face_offsets[:2]
    ring[start:end] = ring[start:end][::-1]
    with pytest.raises(RuntimeError, match="orient"):
        _check_partition(result._replace(face_indices=ring), points, 1, 1.25)


@requires_native
@pytest.mark.parametrize(
    "case,msg",
    [
        ("empty", "one or more"),
        ("out_of_range", "out of range"),
        ("float", "integer"),
        ("unused", "unused"),
        ("missing_axis", "extent"),
        ("duplicate", "Repeated"),
        ("coplanar_duplicate", "Coplanar"),
        ("nonplanar", "tolerance"),
        ("nonfinite", "finite"),
    ],
)
def test_invalid_inputs(case, msg):
    v = _skewed()
    patches = [[0, 1, 2, 3]]
    if case == "empty":
        patches = []
    if case == "out_of_range":
        patches = [[0, 1, 2, 9]]
    if case == "float":
        patches = [[0.0, 1.0, 2.0, 3.0]]
    if case == "unused":
        v = np.vstack([v, [[4, 4, 4]]])
    if case == "missing_axis":
        v[:, 2] = 1.0
    if case == "duplicate":
        v[3] = v[0]
    if case == "coplanar_duplicate":
        patches.append([1, 2, 3, 0])
    if case == "nonplanar":
        v[3, 0] += 0.3
    if case == "nonfinite":
        v[0, 0] = np.inf
    with pytest.raises(ValueError, match=msg):
        partition_planar_patches(v, patches)


@pytest.mark.parametrize(
    "opts",
    [
        {"intersections": 0},
        {"bbox_dilation": 1.0},
        {"bbox_dilation": 5},
        {"planarity_tolerance": 0.0},
        {"planarity_tolerance": np.inf},
    ],
)
def test_invalid_controls(opts):
    with pytest.raises(ValueError, match="budget"):
        partition_planar_patches(_skewed(), [[0, 1, 2, 3]], **opts)


@pytest.mark.parametrize("value", [0, -1, 601, float("inf"), float("nan"), "1", True])
def test_invalid_timeout(value):
    with pytest.raises(ValueError, match="timeout_seconds"):
        partition_planar_patches(_skewed(), [[0, 1, 2, 3]], timeout_seconds=value)


def test_disabled_backend():
    if find_spec("compas_cgal._kinetic_space_partition") is not None:
        pytest.skip("verified in default OFF configuration")
    with pytest.raises(ImportError, match="opt-in"):
        partition_planar_patches(_skewed(), [[0, 1, 2, 3]])
