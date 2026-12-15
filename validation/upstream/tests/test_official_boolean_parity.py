"""Compare binary Boolean bindings to direct CGAL 6.2.1 on unchanged official OFF input."""

import hashlib
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from sindre_cgal import booleans

_UPSTREAM_DIR = "PMP_Boolean_operations/test/PMP_Boolean_operations/data-coref"
_OFF_SHA256 = {
    "cube": "bf2516a540495b07516a718a66f017ea1545407bb4422162500083b32b49bb73",
    "coplanar_with_cube": "56dccdfbd047c5bd54f88d1cac49d38f88b5ff2a747e3eb8aab80f3cd768ef45",
    "cube_interior_tgt": "cec142121b8902092c381172a4fe00ef85ba876aed8ae3d57f5c61e8bf607809",
    "cube_on_cube_edge": "a4f0baa6c51da25b9cc71d89cf29d72b8562f79d25a05a435504aac75d10adff",
    "cube_on_cube_corner": "664f92dcd2c8d513b662b0013c37e0a80f3a6603c6a5654eac9c2c13c999237b",
}
_OPERATIONS = ("union", "intersection", "difference")


def _read_triangular_off(path):
    tokens = [word for line in path.read_text(encoding="ascii").splitlines() for word in line.partition("#")[0].split()]
    assert tokens[0] == "OFF"
    vertices, faces, _ = map(int, tokens[1:4])
    offset = 4 + 3 * vertices
    vertices = np.array(tokens[4:offset], dtype=np.float64).reshape((-1, 3))
    faces = np.array(tokens[offset:], dtype=np.int32).reshape((faces, 4))
    assert np.all(faces[:, 0] == 3)
    return vertices, faces[:, 1:].copy()


@pytest.fixture(scope="module")
def oracle():
    path = Path(os.environ["SINDRE_CGAL_PARITY_BIN"]) / ("boolean_oracle.exe" if os.name == "nt" else "boolean_oracle")
    assert path.is_file(), path
    return path


@pytest.fixture(scope="module")
def inputs():
    directory = Path(os.environ["SINDRE_CGAL_UPSTREAM_ROOT"]) / _UPSTREAM_DIR
    files = {}
    for name, digest in _OFF_SHA256.items():
        path = directory / (name + ".off")
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
        files[name] = (path, _read_triangular_off(path))
    return files


def _native(oracle, operation, path_a, path_b):
    result = subprocess.run(
        [str(oracle), operation, str(path_a), str(path_b)],
        text=True,
        capture_output=True,
        check=True,
        timeout=30,
    )
    header, *edges = result.stdout.strip().splitlines()
    if header == "0":
        return None
    status, face_count, volume, area = header.split()
    assert status == "1"
    return int(face_count), float(volume), float(area), np.array([row.split() for row in edges], dtype=np.float64).reshape((-1, 2, 3))


def _check_geometry(vertices, faces, face_count, volume, area):
    assert np.isfinite(vertices).all()
    if face_count == 0:
        assert vertices.shape == (0, 3)
        assert faces.shape == (0, 3)
        return set()
    assert faces.ndim == 2 and faces.shape[1] == 3 and len(faces)
    assert faces.min() >= 0 and faces.max() < len(vertices)
    assert len(np.unique(faces)) == len(vertices)
    triangles = vertices[faces]
    areas = np.linalg.norm(np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]), axis=1) / 2
    assert np.all(areas > 0)
    signed_volume = np.einsum("ij,ij->i", triangles[:, 0], np.cross(triangles[:, 1], triangles[:, 2])).sum() / 6
    assert signed_volume == pytest.approx(volume, rel=1e-11, abs=1e-11)
    assert areas.sum() == pytest.approx(area, rel=1e-11, abs=1e-11)
    directed = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    assert len({tuple(row) for row in directed}) == len(directed)
    edges = {tuple(map(int, row)) for row in directed}
    assert all((b, a) in edges for a, b in edges)  # closed and consistently oriented
    return edges


def _segment_keys(segments):
    # Canonicalise by geometric endpoint coordinates, not by output indices.
    keys = [tuple(sorted(tuple(row) for row in segment)) for segment in np.round(segments, 10)]
    assert len(keys) == len(set(keys))
    return set(keys)


def _check_sources(vertices, faces, sources, source_meshes):
    assert sources.shape == (len(faces), 2)
    assert np.issubdtype(sources.dtype, np.integer)
    for output_face, (mesh_index, face_index) in zip(faces, sources):
        assert mesh_index in (0, 1)
        src_vertices, src_faces = source_meshes[mesh_index]
        assert 0 <= face_index < len(src_faces)
        source_triangle = src_vertices[src_faces[face_index]]
        origin = source_triangle[0]
        basis = (source_triangle[1:] - origin).T
        xyz = vertices[output_face] - origin
        uv, _, rank, _ = np.linalg.lstsq(basis, xyz.T, rcond=None)
        assert rank == 2
        np.testing.assert_allclose(basis @ uv, xyz.T, atol=1e-10, rtol=0)
        assert np.all(uv >= -1e-10)
        assert np.all(uv.sum(axis=0) <= 1 + 1e-10)


@pytest.mark.parametrize("mesh_b", ["coplanar_with_cube", "cube_interior_tgt", "cube_on_cube_edge", "cube_on_cube_corner"])
@pytest.mark.parametrize("operation", _OPERATIONS)
def test_official_boolean_parity(oracle, inputs, operation, mesh_b):
    path_a, a = inputs["cube"]
    path_b, b = inputs[mesh_b]
    reference = _native(oracle, operation, path_a, path_b)
    # test_corefinement_bool_op_full.cmd records this precise distinction.
    if mesh_b == "cube_on_cube_edge" and operation == "union":
        assert reference is None
        for suffix in ("", "_with_edges", "_with_face_source"):
            run = getattr(booleans, f"boolean_{operation}_mesh_mesh{suffix}")
            with pytest.raises(RuntimeError, match="manifold result"):
                run(a, b)
        return

    assert reference is not None
    count, volume, area, ref_edges = reference
    for suffix in ("", "_with_edges", "_with_face_source"):
        run = getattr(booleans, f"boolean_{operation}_mesh_mesh{suffix}")
        vertices, faces, *extra = run(a, b)
        output_edges = _check_geometry(vertices, faces, count, volume, area)
        if suffix == "_with_edges":
            (edges,) = extra
            assert edges.ndim == 2 and edges.shape[1] == 2
            assert all(tuple(map(int, edge)) in output_edges for edge in edges)
            assert _segment_keys(vertices[edges]) == _segment_keys(ref_edges)
        elif suffix == "_with_face_source":
            _check_sources(vertices, faces, extra[0], (a, b))


@pytest.mark.parametrize("hybrid", [False, True])
@pytest.mark.parametrize("with_sources", [False, True])
def test_official_boolean_failure_and_empty_chain(oracle, inputs, hybrid, with_sources):
    path_a, a = inputs["cube"]
    path_b, b = inputs["cube_on_cube_edge"]
    assert _native(oracle, "union", path_a, path_b) is None
    assert _native(oracle, "intersection", path_a, path_b)[:3] == (0, 0, 0)
    run = booleans.boolean_chain_with_face_source if with_sources else booleans.boolean_chain
    with pytest.raises(RuntimeError, match="manifold result"):
        run([a, b], ["union"], hybrid=hybrid)
    result = run([a, b], ["intersection"], hybrid=hybrid)
    assert [part.shape for part in result] == ([(0, 3), (0, 3), (0, 2)] if with_sources else [(0, 3), (0, 3)])


@pytest.mark.parametrize("hybrid", [False, True])
def test_edge_touching_xor_does_not_silently_return_empty(oracle, inputs, hybrid):
    path_a, a = inputs["cube"]
    path_b, b = inputs["cube_on_cube_edge"]
    # Disjoint interiors make XOR equal to union in this touching pair.
    assert _native(oracle, "union", path_a, path_b) is None
    with pytest.raises(RuntimeError, match="manifold result"):
        booleans.boolean_chain([a, b], ["xor"], hybrid=hybrid)


def test_multi_against_direct_cgal(oracle, tmp_path):
    """同一对接触的整数立方体独立对照原生槽位、状态和几何。"""
    def box(low, high):
        x, y, z = low
        X, Y, Z = high
        vertices = np.array([(x,y,z),(X,y,z),(X,Y,z),(x,Y,z),(x,y,Z),(X,y,Z),(X,Y,Z),(x,Y,Z)], dtype=np.float64)
        faces = np.array([(0,2,1),(0,3,2),(4,5,6),(4,6,7),(0,1,5),(0,5,4),
                          (1,2,6),(1,6,5),(2,3,7),(2,7,6),(3,0,4),(3,4,7)], dtype=np.int32)
        return vertices, faces

    a, b = box((0,0,0), (4,4,4)), box((1,1,2), (3,3,4))
    paths = [tmp_path / name for name in ("a.off", "b.off")]
    for path, (vertices, faces) in zip(paths, (a,b)):
        with path.open("w", encoding="ascii") as stream:
            stream.write(f"OFF\n{len(vertices)} {len(faces)} 0\n")
            np.savetxt(stream, vertices, fmt="%d")
            np.savetxt(stream, np.column_stack([np.full(len(faces), 3), faces]), fmt="%d")
    run = subprocess.run([str(oracle), "multi_fixture", *map(str, paths)], text=True, capture_output=True,
                         check=True, timeout=30)
    rows = [line.split() for line in run.stdout.splitlines()]
    assert [int(row[0]) for row in rows] == [1, 1, 0, 1]
    assert all(int(rows[i][1]) == 1 for i in (0, 1, 3))
    assert [float(rows[i][3]) for i in (0, 1, 3)] == [64., 8., 0.]
    operations = ("union", "intersection", "reverse_difference")
    result = booleans.boolean_mesh_mesh_multi(a, b, operations=operations)
    assert list(result) == list(operations)
    for i, name in zip((0, 1, 3), operations):
        _, _, count, volume, area = rows[i]
        _check_geometry(*result[name], int(count), float(volume), float(area))
