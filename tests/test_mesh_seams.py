"""BGL 原生切缝的物化、来源、流形和参数化拓扑回归。"""

from collections import Counter

import numpy as np
import pytest

from compas_cgal.mesh_seams import cut_mesh_seams


SQUARE_V = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
SQUARE_F = np.array([[0, 1, 2], [0, 2, 3]])
TETRA_V = np.vstack((np.zeros((1, 3)), np.eye(3)))
TETRA_F = np.array([[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]])


def edge_counts(faces):
    return Counter(tuple(sorted((a, b))) for face in faces for a, b in zip(face, np.roll(face, -1)))


def border_edges(faces):
    return {e for e, n in edge_counts(faces).items() if n == 1}


def verify(vertices, faces, cuts, result):
    v, f, source, sides = result
    assert v.dtype == np.float64 and f.dtype == source.dtype == sides.dtype == np.int32
    assert f.shape == faces.shape and sides.shape == (len(cuts), 2, 2)
    np.testing.assert_array_equal(source[:len(vertices)], np.arange(len(vertices)))
    np.testing.assert_array_equal(v, vertices[source])
    np.testing.assert_array_equal(faces, source[f])
    border = border_edges(f)
    assert len(border) == len(border_edges(faces)) + 2*len(cuts)
    for seam, copies in zip(cuts, sides):
        assert not np.array_equal(copies[0], copies[1])
        np.testing.assert_array_equal(source[copies], np.broadcast_to(seam, (2, 2)))
        assert all(tuple(sorted(pair)) in border for pair in copies)


def test_cut_open_square_diagonal_into_two_triangles():
    cuts = np.array([[2, 0]])  # 输入边方向逆于原始索引排序。
    result = cut_mesh_seams((SQUARE_V, SQUARE_F), cuts)
    verify(SQUARE_V, SQUARE_F, cuts, result)
    v, f, source, sides = result
    assert len(v) == 6 and set(f[0]).isdisjoint(f[1])
    assert sorted(source.tolist()) == [0, 0, 1, 2, 2, 3]


def test_triangle_loop_separates_closed_shell():
    cuts = [[0, 1], [1, 2], [2, 0]]
    result = cut_mesh_seams((TETRA_V, TETRA_F), cuts)
    verify(TETRA_V, TETRA_F, cuts, result)
    v, f, _, _ = result
    assert len(v) == 7 and set(f[0]).isdisjoint(f[1:].flat)


def test_short_slit_cuts_only_middle_vertex():
    cuts = [[0, 1], [1, 2]]
    result = cut_mesh_seams((TETRA_V, TETRA_F), cuts)
    verify(TETRA_V, TETRA_F, cuts, result)
    assert result[2].tolist() == [0, 1, 2, 3, 1]


def torus(m, n):
    v, f = [], []
    for i in range(m):
        for j in range(n):
            u, w = 2*np.pi*i/m, 2*np.pi*j/n
            v.append([(3+np.cos(w))*np.cos(u), (3+np.cos(w))*np.sin(u), np.sin(w)])
            a, b = i*n+j, ((i+1) % m)*n+j
            c, d = ((i+1) % m)*n+(j+1) % n, i*n+(j+1) % n
            f.extend([[a,b,c],[a,c,d]])
    return np.array(v), np.array(f)


def test_torus_two_generators_give_one_disk_boundary():
    m, n = 6, 5
    v, f = torus(m, n)
    c1, c2 = np.arange(0, len(v), n), np.arange(n)
    cuts = list(zip(c1, np.roll(c1, -1))) + list(zip(c2, np.roll(c2, -1)))
    result = cut_mesh_seams((v, f), cuts)
    verify(v, f, cuts, result)
    cv, cf, source, _ = result
    assert len(cv)-len(edge_counts(cf))+len(cf) == 1
    assert sum(source == 0) == 4
    adjacency = {}
    for a, b in border_edges(cf):
        adjacency.setdefault(a, []).append(b)
        adjacency.setdefault(b, []).append(a)
    assert all(len(neighbors) == 2 for neighbors in adjacency.values())
    seen, todo = set(), [next(iter(adjacency))]
    while todo:
        u = todo.pop()
        if u in seen:
            continue
        seen.add(u)
        todo.extend(adjacency[u])
    assert len(seen) == 2*(m+n) == len(adjacency)


def test_no_seams_changes_nothing_and_isolated_point_survives():
    v = np.vstack((SQUARE_V, [7, 8, 9]))
    f = SQUARE_F.copy()
    v.setflags(write=False)
    f.setflags(write=False)
    result = cut_mesh_seams((v, f), [])
    verify(v, f, [], result)
    np.testing.assert_array_equal(result[0], v)
    np.testing.assert_array_equal(result[1], f)


@pytest.mark.parametrize("e", [[[0, 2], [2, 0]], [[0, 1]], [[1, 3]],
                              [[0, 0]], [[0, 4]], [[-1, 2]], [[0., 2.]], [[0, 2, 3]]])
def test_invalid_seam_edge_inputs(e):
    with pytest.raises(ValueError):
        cut_mesh_seams((SQUARE_V, SQUARE_F), e)


def test_parallel_boundary_edges_are_explicitly_rejected():
    with pytest.raises(ValueError, match="parallel edges"):
        cut_mesh_seams((TETRA_V, TETRA_F), [[0, 1]])


def test_nonmanifold_input_is_rejected_even_without_seams():
    vertices = np.vstack((TETRA_V, -TETRA_V[1:]))
    extra = np.where(TETRA_F == 0, 0, TETRA_F+3)
    with pytest.raises(ValueError):
        cut_mesh_seams((vertices, np.vstack((TETRA_F, extra))), [])


def test_native_seam_enables_arap_on_cylinder_disk():
    from compas_cgal.parameterization import parameterize_disk

    m, n = 10, 5
    v = np.array([
        [1.6*np.cos(2*np.pi*i/m), 1.6*np.sin(2*np.pi*i/m), 0.6*j]
        for i in range(m) for j in range(n)
    ])
    faces = []
    for i in range(m):
        for j in range(n-1):
            a, b = i*n+j, ((i+1) % m)*n+j
            faces.extend([[a, b, b+1], [a, b+1, a+1]])
    f = np.array(faces)
    seam = np.column_stack((np.arange(n-1), np.arange(1, n)))
    cv, cf, source, sides = cut_mesh_seams((v, f), seam)
    verify(v, f, seam, (cv, cf, source, sides))
    uv = parameterize_disk((cv, cf), method="arap")
    assert uv.shape == (len(cv), 2)
    a, b = np.array(list(edge_counts(cf))).T
    ratio = (np.linalg.norm(uv[a]-uv[b], axis=1)/np.linalg.norm(cv[a]-cv[b], axis=1))
    np.testing.assert_allclose(ratio, 1, atol=5e-3, rtol=0)
