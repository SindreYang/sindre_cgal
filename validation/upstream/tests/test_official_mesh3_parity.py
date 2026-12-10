"""与直接 CGAL Mesh_3 对照官方三角壳 sphere.off 的体网格。"""

import hashlib
import os
import subprocess
from collections import Counter
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest

from sindre_cgal.volume_meshing import tetrahedralize_closed_surface

_SPHERE = "Mesh_3/test/Mesh_3/data/sphere.off"
_SHA256 = "57cc90b9fc3bbb2d2c474c8ee15ebdfd4ec1945474db00389e12b55bd832593c"


def _read_off(path):
    data = path.read_text(encoding="ascii").split()
    assert data[0] == "OFF"
    nv, nf, _ = (int(i) for i in data[1:4])
    assert (nv, nf) == (162, 320)
    vertices = np.array(data[4 : 4 + nv * 3], dtype=np.float64).reshape(nv, 3)
    faces = np.array(data[4 + nv * 3 :], dtype=np.int32).reshape(nf, 4)
    assert (faces[:, 0] == 3).all()
    return vertices, faces[:, 1:]


def _metrics(v, t, labels):
    assert np.isfinite(v).all()
    assert (t >= 0).all() and (t < len(v)).all()
    assert set(labels) == {1}
    assert len(np.unique(np.sort(t, axis=1), axis=0)) == len(t)
    q = v[t]
    six = np.linalg.det(q[:, 1:] - q[:, :1])
    assert np.all(six > 0)
    volume = six.sum() / 6
    centroid = np.average(q.mean(axis=1), weights=six, axis=0)
    owners = defaultdict(list)
    for i, row in enumerate(t):
        for face in combinations(row, 3):
            owners[tuple(sorted(face))].append(i)
    assert all(1 <= len(cells) <= 2 for cells in owners.values())
    boundary = {f: cells[0] for f, cells in owners.items() if len(cells) == 1}
    graph = defaultdict(set)
    for cells in owners.values():
        if len(cells) == 2:
            a, b = cells
            graph[a].add(b)
            graph[b].add(a)
    seen, pending = {0}, [0]
    while pending:
        for n in graph[pending.pop()] - seen:
            seen.add(n)
            pending.append(n)
    assert len(seen) == len(t)
    boundary_vertices = {i for f in boundary for i in f}
    edge_incidence = Counter(e for face in boundary for e in combinations(face, 2))
    assert all(n == 2 for n in edge_incidence.values())
    assert len(boundary_vertices) - len(edge_incidence) + len(boundary) == 2
    radii = np.linalg.norm(v[list(boundary_vertices)], axis=1)
    assert (radii >= 0.46).all() and (radii <= 0.51).all()
    return volume, centroid, boundary


def test_mesh3_official_sphere_direct_parity(tmp_path):
    source = Path(os.environ["SINDRE_CGAL_UPSTREAM_ROOT"]) / _SPHERE
    with source.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == _SHA256
    executable = Path(os.environ["SINDRE_CGAL_PARITY_BIN"]) / ("mesh3_oracle.exe" if os.name == "nt" else "mesh3_oracle")
    output = tmp_path / "direct-cgal.txt"
    subprocess.run([str(executable.resolve()), str(source.resolve()), str(output)], check=True, timeout=120)
    direct = np.loadtxt(output, ndmin=2)
    assert direct.shape[1] == 13
    native_v, inv = np.unique(direct[:, 1:].reshape(-1, 3), return_inverse=True, axis=0)
    native_t, native_labels = inv.reshape(-1, 4), direct[:, 0].astype(np.int32)
    v, f = _read_off(source)
    points, tets, labels, boundary_faces, patches = tetrahedralize_closed_surface((v, f), cell_size=0.18, seed=0)
    volume, centroid, boundary = _metrics(points, tets, labels)
    direct_volume, direct_centroid, _ = _metrics(native_v, native_t, native_labels)
    # Mesh_3 approximates an input shell; even otherwise legal triangulations may differ.
    source_volume = np.linalg.det(v[f]).sum() / 6
    assert direct_volume == pytest.approx(source_volume, rel=0.08)
    assert volume == pytest.approx(direct_volume, rel=0.025)
    np.testing.assert_allclose(centroid, direct_centroid, atol=0.01, rtol=0.0)
    assert len(boundary_faces) == len(boundary)
    assert len(patches) == len(boundary_faces) and (patches > 0).all()
    assert set(map(tuple, np.sort(boundary_faces, axis=1))) == boundary.keys()
    for face in boundary_faces:
        tet = tets[boundary[tuple(sorted(face))]]
        (opposite,) = set(tet) - set(face)
        a, b, c = points[face]
        assert np.dot(np.cross(b - a, c - a), points[opposite] - a) < 0


def test_mesh3_boundary_rejects_open_source():
    source = Path(os.environ["SINDRE_CGAL_UPSTREAM_ROOT"]) / _SPHERE
    v, f = _read_off(source)
    with pytest.raises(ValueError, match="[Cc]losed|[Bb]oundary|[Mm]anifold"):
        tetrahedralize_closed_surface((v, f[1:]), cell_size=0.18, seed=0)
