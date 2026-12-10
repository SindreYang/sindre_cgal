"""与 CGAL 6.2.1 原生四面体重网格比较同一官方 Medit 文件。"""

import hashlib
import os
import subprocess
from collections import Counter
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest

from sindre_cgal.tetrahedral_remeshing import remesh_tetrahedra

_SPHERE = "Tetrahedral_remeshing/test/Tetrahedral_remeshing/data/sphere.mesh"
_SHA256 = "85d369ab484ecfecc0a461d85ca309e910f9ea0548d7bf9308256455ad741318"


def _original_mesh(path):
    lines = path.read_text(encoding="ascii").splitlines()
    vertices = lines.index("Vertices")
    tets = lines.index("Tetrahedra")
    v = np.loadtxt(lines[vertices + 2:vertices + 2 + int(lines[vertices + 1])], usecols=(0, 1, 2))
    t = np.loadtxt(lines[tets + 2:tets + 2 + int(lines[tets + 1])], dtype=np.int32)
    assert (len(v), len(t)) == (757, 3586)
    return v, t[:, :4] - 1, t[:, 4]


def _invariants(vertices, cells, materials):
    assert np.isfinite(vertices).all()
    assert (cells >= 0).all() and (cells < len(vertices)).all()
    assert set(np.unique(materials)) == {1}
    assert len(np.unique(np.sort(cells, axis=1), axis=0)) == len(cells)
    tetrahedra = vertices[cells]
    signed6 = np.linalg.det(tetrahedra[:, 1:] - tetrahedra[:, :1])
    assert np.all(signed6 > 0)
    faces = defaultdict(list)
    for i, row in enumerate(cells):
        for face in combinations(row, 3):
            faces[tuple(sorted(face))].append(i)
    assert all(len(adjacent) in (1, 2) for adjacent in faces.values())
    graph = defaultdict(set)
    boundary = []
    for face, adjacent in faces.items():
        if len(adjacent) == 1:
            boundary.append(face)
        else:
            u, v = adjacent
            graph[u].add(v)
            graph[v].add(u)
    visited, pending = {0}, [0]
    while pending:
        for u in graph[pending.pop()] - visited:
            visited.add(u)
            pending.append(u)
    assert len(visited) == len(cells)
    edges = Counter(tuple(sorted(e)) for f in boundary for e in combinations(f, 2))
    boundary_vertices = set(v for f in boundary for v in f)
    assert all(n == 2 for n in edges.values())
    assert len(boundary_vertices) - len(edges) + len(boundary) == 2
    coordinates = {tuple(sorted(tuple(vertices[i]) for i in f)) for f in boundary}
    return coordinates, float(signed6.sum() / 6.0)


def test_official_sphere_remeshing_cpp_python(tmp_path):
    source = Path(os.environ["SINDRE_CGAL_UPSTREAM_ROOT"]) / _SPHERE
    with source.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == _SHA256
    executable = Path(os.environ["SINDRE_CGAL_PARITY_BIN"]) / ("volume_oracle.exe" if os.name == "nt" else "volume_oracle")
    result = tmp_path / "direct-cgal.txt"
    subprocess.run([str(executable.resolve()), str(source.resolve()), str(result)], check=True, timeout=120)
    raw = np.loadtxt(result, ndmin=2)
    assert raw.shape[1] == 13
    native_v, inv = np.unique(raw[:, 1:].reshape(-1, 3), return_inverse=True, axis=0)
    native_t, native_l = inv.reshape(-1, 4), raw[:, 0].astype(np.int32)
    v, t, labels = _original_mesh(source)
    snapshots = (v.copy(), t.copy(), labels.copy())
    python_mesh = remesh_tetrahedra(v, t, 0.1, labels=labels, iterations=1, remesh_boundaries=False)
    for array, snapshot in zip((v, t, labels), snapshots):
        np.testing.assert_array_equal(array, snapshot)
    points = v[t]
    # Medit input may express either winding; normalize only for original-volume checks.
    signs = np.linalg.det(points[:, 1:] - points[:, :1])
    flipped = t.copy()
    flipped[signs < 0, :2] = flipped[signs < 0, :2][:, ::-1]
    source_boundary, source_volume = _invariants(v, flipped, labels)
    direct_boundary, direct_volume = _invariants(native_v, native_t, native_l)
    python_boundary, python_volume = _invariants(*python_mesh)
    assert direct_boundary == source_boundary == python_boundary
    assert direct_volume == pytest.approx(source_volume, rel=2e-12, abs=1e-14)
    assert python_volume == pytest.approx(direct_volume, rel=2e-12, abs=1e-14)


def test_tetrahedral_api_rejects_degenerate_cell():
    vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])
    with pytest.raises(ValueError, match="[Dd]egenerate|[Cc]oplanar"):
        remesh_tetrahedra(vertices, np.array([[0, 1, 2, 3]]), 0.1)
