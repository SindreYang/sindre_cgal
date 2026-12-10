"""Direct upstream CGAL versus installed sindre_cgal on unchanged CGAL 6.2.1 OFF assets."""

import hashlib
import json
import os
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from sindre_cgal import repair

_SUITE = "PMP_Boolean_operations/test/PMP_Boolean_operations/"
_COMMAND = _SUITE + "test_snap_rounding.cmd"
_DETECT = (
    ("Data/data/meshes/elephant.off", False),
    ("Data/data/meshes/mannequin-devil.off", True),
    ("Polygon_mesh_processing/test/Polygon_mesh_processing/data/overlapping_triangles.off", True),
    ("Data/data/meshes/degeneracies/degtri_single.off", True),
)
_MANIFEST = Path(__file__).resolve().parents[1] / "fixtures.sha256"
_HASHES = {
    name: checksum
    for checksum, name in (
        line.split("  ", 1)
        for line in _MANIFEST.read_text(encoding="ascii").splitlines()
        if line and not line.startswith("#")
    )
}


@pytest.fixture(scope="session")
def upstream_root():
    """Require the verified, version-pinned fixture tree explicitly."""
    return Path(os.environ["SINDRE_CGAL_UPSTREAM_ROOT"]).resolve(strict=True)


@pytest.fixture(scope="session")
def oracle_bin():
    """Use the independently compiled direct-CGAL executable."""
    directory = Path(os.environ["SINDRE_CGAL_PARITY_BIN"])
    return (directory / ("repair_oracle.exe" if os.name == "nt" else "repair_oracle")).resolve(strict=True)


def checked_path(root, relative):
    path = root / _SUITE / relative if "/" not in relative or relative.startswith(("data-autoref/", "data-snap_rounding/")) else root / relative
    assert hashlib.sha256(path.read_bytes()).hexdigest() == _HASHES[path.relative_to(root).as_posix()]
    return path


def call_oracle(binary, operation, fixture, *args):
    completed = subprocess.run([str(binary), operation, str(fixture), *map(str, args)], capture_output=True, text=True, timeout=180, check=True)
    try:
        return json.loads(completed.stdout)
    except ValueError as error:
        raise AssertionError(f"Oracle invalid output: {completed.stdout!r}; {completed.stderr!r}") from error


def read_off(path):
    """Decode input indices without letting Python's mesh readers merge or reindex them."""
    with path.open(encoding="ascii") as stream:
        rows = (line.partition("#")[0].split() for line in stream)
        rows = iter(row for row in rows if row)
        header = next(rows)
        assert header[0] == "OFF"
        nv, nf, _ = map(int, header[1:] or next(rows))
        v = [list(map(float, next(rows)[:3])) for _ in range(nv)]
        f = []
        for _ in range(nf):
            row = next(rows)
            assert row[0] == "3", (path, row)
            f.append(list(map(int, row[1:4])))
    return np.asarray(v, dtype=np.float64).reshape(-1, 3), np.asarray(f, dtype=np.int32).reshape(-1, 3)


def topology(v, f):
    """Compare unordered incidence counts and Euler characteristic without a manifold assumption."""
    assert len(f) and np.isfinite(v).all() and f.min() >= 0 and f.max() < len(v)
    edges = np.sort(np.concatenate((f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]])), axis=1)
    _, multiplicities = np.unique(edges, return_counts=True, axis=0)
    # Interior edge subdivisions change incidence 2 counts, not the soup's Euler count.
    return len(np.unique(f)) - len(multiplicities) + len(f), Counter(map(int, multiplicities))


def summaries(v, f):
    """Measure full-soup area, area-weighted centroid, and bounds independent of array order."""
    tri = v[f]
    area = 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    assert np.all(area > 0)
    return np.r_[area.sum(), np.average(tri.mean(axis=1), axis=0, weights=area), tri.min(axis=(0, 1)), tri.max(axis=(0, 1))]


def sample_distance(vertices, faces, ref_vertices, ref_faces):
    """Max point-to-triangle distance on local witness sites, not a continuous Hausdorff claim."""
    tri = vertices[faces]
    sites = np.unique(np.vstack((tri.reshape(-1, 3), tri.mean(axis=1), *(tri[:, [i, j]].mean(axis=1) for i, j in ((0, 1), (1, 2), (2, 0))))), axis=0)
    a, b, c = ref_vertices[ref_faces].transpose(1, 0, 2)
    ab, ac = b - a, c - a
    def dot(x, y):
        return np.sum(x * y, axis=-1)
    normal = np.cross(ab, ac)
    normal_sq = dot(normal, normal)
    assert np.all(normal_sq > 0)
    max_distance_sq = 0.0
    for start in range(0, len(sites), 128):
        p = sites[start:start + 128, None, :]
        ap = p - a
        normal_proj = dot(ap, normal)
        projection = p - normal * (normal_proj / normal_sq)[..., None]
        # The nearest interior point is the plane projection iff in all three same-side tests.
        inside = np.logical_and.reduce([dot(np.cross(edge, projection - origin), normal) >= 0 for origin, edge in ((a, ab), (b, c - b), (c, a - c))])
        candidate = np.where(inside, normal_proj * normal_proj / normal_sq, np.inf)
        for origin, edge in ((a, ab), (b, c - b), (c, a - c)):
            d = p - origin
            t = np.clip(dot(d, edge) / dot(edge, edge), 0, 1)
            residual = d - t[..., None] * edge
            candidate = np.minimum(candidate, dot(residual, residual))
        max_distance_sq = max(max_distance_sq, float(np.max(np.min(candidate, axis=1))))
    return np.sqrt(max_distance_sq)


@pytest.mark.parametrize(("relative", "expected"), _DETECT, ids=["clean-elephant", "crossing-mannequin", "coplanar-overlap", "degenerate-single"])
def test_official_original_self_intersection_pairs(upstream_root, oracle_bin, relative, expected):
    path = checked_path(upstream_root, relative)
    v, f = read_off(path)
    reference = call_oracle(oracle_bin, "intersections", path)
    assert reference["has"] is expected
    pairs = np.asarray(reference["pairs"], dtype=np.int32).reshape(-1, 2)
    if relative.endswith("degtri_single.off"):
        np.testing.assert_array_equal(pairs, [[0, 0]])
    np.testing.assert_array_equal(repair.get_self_intersections(v, f), pairs)
    assert repair.has_self_intersections(v, f) is expected


# All 37 official command entries, pinned by the test command and raw mesh checksums.
_SNAP_PATHS = tuple(name.removeprefix(_SUITE) for name in _HASHES if name.startswith((_SUITE + "data-autoref/", _SUITE + "data-snap_rounding/")))


@pytest.mark.parametrize("relative", _SNAP_PATHS, ids=[p.removesuffix(".off") for p in _SNAP_PATHS])
def test_official_original_default_snap_rounding(upstream_root, oracle_bin, tmp_path, relative):
    cases = {name: (int(nv), int(nf)) for name, nv, nf in (line.split() for line in checked_path(upstream_root, _COMMAND).read_text(encoding="ascii").splitlines())}
    assert set(cases) == set(_SNAP_PATHS)
    path = checked_path(upstream_root, relative)
    v, f = read_off(path)
    output = tmp_path / "refined.off"
    reference = call_oracle(oracle_bin, "snap", path, output)
    assert reference["success"] and not reference["has"], reference
    assert (reference["vertices"], reference["faces"]) == cases[relative]
    v_cpp, f_cpp = read_off(output)
    v_py, f_py = repair.autorefine(v, f)
    assert (len(v_py), len(f_py)) == cases[relative]
    np.testing.assert_array_equal(repair.get_self_intersections(v_py, f_py), np.empty((0, 2), dtype=np.int32))
    assert not repair.has_self_intersections(v_py, f_py)
    assert topology(v_py, f_py) == topology(v_cpp, f_cpp)
    scale = max(float(np.ptp(v, axis=0).max()), 1.0)
    np.testing.assert_allclose(summaries(v_py, f_py), summaries(v_cpp, f_cpp), rtol=2e-10, atol=scale * 2e-10)
    # Full triangle metric on small fixtures; cap quadratic Python cost for large cases.
    if len(f_py) <= 400:
        assert sample_distance(v_py, f_py, v_cpp, f_cpp) <= scale * 5e-9
        assert sample_distance(v_cpp, f_cpp, v_py, f_py) <= scale * 5e-9


@pytest.mark.parametrize("invalid", ["negative", "out-of-bounds", "fractional", "nonfinite", "zero-iterations", "zero-grid", "too-fine-grid"])
def test_binding_rejects_invalid_official_fixture_variants(upstream_root, invalid):
    path = checked_path(upstream_root, "data-snap_rounding/intersection_when_rounded_1.off")
    v, f = read_off(path)
    kwargs = {}
    if invalid == "negative":
        f[0, 0] = -1
    elif invalid == "out-of-bounds":
        f[0, 0] = len(v)
    elif invalid == "fractional":
        f = f.astype(np.float64)
        f[0, 0] += 0.5
    elif invalid == "nonfinite":
        v[0, 0] = np.nan
    elif invalid == "zero-iterations":
        kwargs["iterations"] = 0
    elif invalid == "zero-grid":
        kwargs["grid_size"] = 0
    else:
        kwargs["grid_size"] = 52
    if not kwargs:
        for operation in (repair.get_self_intersections, repair.has_self_intersections):
            with pytest.raises(ValueError):
                operation(v, f)
    # Invalid index/coordinate input isn't passed to CGAL: its preconditions require valid arrays.
    with pytest.raises(ValueError):
        repair.autorefine(v, f, **kwargs)


def test_binding_does_not_publish_cgal_partial_refinement(upstream_root, oracle_bin, tmp_path):
    path = checked_path(upstream_root, "data-autoref/test_02.off")
    v, f = read_off(path)
    reference = call_oracle(oracle_bin, "snap", path, tmp_path / "partial.off", 1, 23)
    assert not reference["success"], reference
    with pytest.raises(RuntimeError, match="nonempty intersection-free soup"):
        repair.autorefine(v, f, iterations=1, grid_size=23)
