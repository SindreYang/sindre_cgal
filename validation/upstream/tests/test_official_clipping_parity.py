"""Compare installed clipping bindings to CGAL 6.2.1 on the original OFF fixture."""

import hashlib
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from sindre_cgal.mesh_clipping import clip_mesh_plane

OFFICIAL_CUBE = "PMP_Boolean_operations/test/PMP_Boolean_operations/data-coref/cube.off"
CUBE_SHA256 = "bf2516a540495b07516a718a66f017ea1545407bb4422162500083b32b49bb73"


def _parse_triangular_off(data):
    records = [content for line in data.splitlines() if (content := line.split("#", 1)[0].strip())]
    assert records[0] == "OFF"
    nv, nf, _ = map(int, records[1].split())
    v = np.array(
        [list(map(float, line.split())) for line in records[2 : 2 + nv]],
        dtype=np.float64,
    ).reshape(nv, 3)
    f = np.array(
        [list(map(int, line.split())) for line in records[2 + nv :]],
        dtype=np.int32,
    ).reshape(nf, 4)
    assert (f[:, 0] == 3).all()
    return v, f[:, 1:].copy()


@pytest.fixture(scope="module")
def cube():
    source = Path(os.environ["SINDRE_CGAL_UPSTREAM_ROOT"]) / OFFICIAL_CUBE
    data = source.read_bytes()
    assert hashlib.sha256(data).hexdigest() == CUBE_SHA256
    return source, _parse_triangular_off(data.decode("ascii"))


def _oracle(path, plane, cap):
    executable = "clipping_oracle.exe" if os.name == "nt" else "clipping_oracle"
    result = subprocess.run(
        [str((Path(os.environ["SINDRE_CGAL_PARITY_BIN"]) / executable).resolve()), str(path.resolve()), *map(str, plane), str(int(cap))],
        check=True,
        capture_output=True,
        text=True,
        timeout=90,
    )
    return _parse_triangular_off(result.stdout)


def _components(n, edges):
    # A connected triangulated disk can have different diagonals in either result.
    graph = [set() for _ in range(n)]
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    unvisited = {v for v in range(n) if graph[v]}
    count = 0
    while unvisited:
        count += 1
        todo = [unvisited.pop()]
        while todo:
            for neighbor in graph[todo.pop()] & unvisited:
                unvisited.remove(neighbor)
                todo.append(neighbor)
    return count


def _properties(mesh, plane, *, cut_boundary_only=True):
    v, f = mesh
    assert v.ndim == f.ndim == 2 and v.shape[1] == f.shape[1] == 3
    assert np.isfinite(v).all()
    if not len(f):
        assert len(v) == 0
        return None
    assert f.min() >= 0 and f.max() < len(v)
    assert np.array_equal(np.unique(f), np.arange(len(v)))
    a, b, c = v[f].transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
    assert np.all(areas > 0)
    assert np.max(v @ np.array(plane[:3]) + plane[3]) <= 5e-13
    directed = np.concatenate((f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]))
    unique, ix, counts = np.unique(np.sort(directed, axis=1), axis=0, return_inverse=True, return_counts=True)
    assert np.all(counts <= 2)
    signs = np.where(directed[:, 0] < directed[:, 1], 1, -1)
    assert np.all(np.bincount(ix.reshape(-1), weights=signs)[counts == 2] == 0)
    boundary = unique[counts == 1]
    if len(boundary):
        vertex_degree = np.bincount(boundary.ravel(), minlength=len(v))
        assert np.isin(vertex_degree, (0, 2)).all()
        if cut_boundary_only:
            assert np.allclose(v[np.unique(boundary)] @ plane[:3] + plane[3], 0, atol=5e-13)
    euler = len(v) - len(unique) + len(f)
    components = _components(len(v), unique)
    loops = _components(len(v), boundary)
    perimeter = np.linalg.norm(v[boundary[:, 0]] - v[boundary[:, 1]], axis=1).sum()
    signed_volume = np.einsum("ij,ij->", a, np.cross(b, c)) / 6 if not loops else None
    if signed_volume is not None:
        assert signed_volume > 0
    return (components, euler, loops), (areas.sum(), perimeter, signed_volume)


@pytest.mark.parametrize(
    ("name", "plane", "keep", "cap", "topology", "known_volume"),
    [
        ("official-coplanar-capped", (0, 0, 1, -1), "negative", True, (1, 2, 0), 1),
        ("official-coplanar-compact", (0, 0, 1, -1), "negative", False, (1, 2, 0), 1),
        ("official-oblique-capped", (-0.236474, 0.437732, 0.867451, -0.838791), "negative", True, (1, 2, 0), None),
        ("official-empty", (0, 0, 1, 2), "negative", False, None, None),
        ("official-full", (0, 0, 1, -2), "negative", False, (1, 2, 0), 1),
        ("analytic-half-capped", (0, 0, 1, -0.5), "negative", True, (1, 2, 0), 0.5),
        ("analytic-other-half-capped", (0, 0, 1, -0.5), "positive", True, (1, 2, 0), 0.5),
        ("analytic-half-open", (0, 0, 1, -0.5), "negative", False, (1, 1, 1), None),
    ],
    ids=lambda value: value if isinstance(value, str) else None,
)
def test_clip_same_official_input(cube, name, plane, keep, cap, topology, known_volume):
    path, mesh = cube
    retained = tuple(-x for x in plane) if keep == "positive" else plane
    direct = _properties(_oracle(path, retained, cap), retained)
    wrapped = _properties(clip_mesh_plane(mesh, plane, keep=keep, cap=cap), retained)
    if topology is None:
        assert direct is wrapped is None
        return
    assert direct[0] == wrapped[0] == topology, name
    for expected, actual in zip(direct[1], wrapped[1]):
        if expected is None:
            assert actual is None
        else:
            assert actual == pytest.approx(expected, rel=2e-12, abs=2e-13)
    if known_volume is not None:
        assert wrapped[1][-1] == pytest.approx(known_volume, abs=2e-13)


def test_clip_rejects_zero_normal_and_capping_open_input(cube):
    _, mesh = cube
    with pytest.raises(ValueError, match="nonzero normal"):
        clip_mesh_plane(mesh, (0, 0, 0, 1))
    opened = clip_mesh_plane(mesh, (0, 0, 1, -0.5))
    assert _properties(opened, (0, 0, 1, -0.5))[0] == (1, 1, 1)
    with pytest.raises(ValueError, match="closed mesh"):
        clip_mesh_plane(opened, (1, 0, 0, -0.5), cap=True)


def test_clip_official_open_mesh_keeps_coplanar_faces():
    # Official compact clip case: the open input is already in the halfspace.
    path = Path(os.environ["SINDRE_CGAL_UPSTREAM_ROOT"]) / OFFICIAL_CUBE.replace("cube.off", "open_large_cube.off")
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == "326a9d52a50dc2fbbe4e6b751392ffd0addd2aa967a2a19c66ed2c5b03babb68"
    mesh = _parse_triangular_off(data.decode("ascii"))
    plane = (0, 0, 1, -1)
    before = _properties(mesh, plane, cut_boundary_only=False)
    cxx = _properties(_oracle(path, plane, False), plane, cut_boundary_only=False)
    py = _properties(clip_mesh_plane(mesh, plane), plane, cut_boundary_only=False)
    assert before[0] == cxx[0] == py[0]
    assert py[1][:2] == pytest.approx(cxx[1][:2], rel=2e-12)
    assert py[1][:2] == pytest.approx(before[1][:2], rel=2e-12)
    assert before[1][2] is cxx[1][2] is py[1][2] is None
    with pytest.raises(ValueError, match="closed mesh"):
        clip_mesh_plane(mesh, plane, cap=True)
