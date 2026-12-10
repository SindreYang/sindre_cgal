"""属二闭合商、跨缝图幅、辅助点与真实输入的原生回归。"""
import numpy as np
import pytest

from sindre_cgal.bolza_triangulation import get_bolza_delaunay


def check_closed_genus_two(t):
    n = len(t.faces)
    assert t.faces.shape == t.neighbors.shape == t.neighbor_sides.shape == (n, 3)
    assert t.lifted_faces.shape == (n, 3, 2)
    assert t.vertices.shape[1] == 2
    assert np.all(np.linalg.norm(t.lifted_faces, axis=2) < 1)
    assert len(t.vertices) - 3 * n // 2 + n == -2
    local = t.lifted_faces
    a = local[:, 1] - local[:, 0]
    b = local[:, 2] - local[:, 0]
    assert np.all(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0] > 0)
    assert set(t.faces.flat) == set(range(len(t.vertices)))
    # 同一条边的两个提升可位于不同图幅，但双曲长度应完全一致。
    p = local[:, [1, 2, 0]]
    q = local[:, [2, 0, 1]]
    edge_metric = np.sum((p - q) ** 2, axis=-1) / (
        (1 - np.sum(p**2, axis=-1)) * (1 - np.sum(q**2, axis=-1))
    )
    np.testing.assert_allclose(
        edge_metric, edge_metric[t.neighbors, t.neighbor_sides], rtol=1e-12, atol=1e-14
    )
    seen = set()
    pending = [0]
    while pending:
        i = pending.pop()
        if i in seen:
            continue
        seen.add(i)
        pending.extend(t.neighbors[i].tolist())
        for k in range(3):
            j, side = t.neighbors[i, k], t.neighbor_sides[i, k]
            assert t.neighbors[j, side] == i and t.neighbor_sides[j, side] == k
            assert t.faces[i, (k + 1) % 3] == t.faces[j, (side + 2) % 3]
            assert t.faces[i, (k + 2) % 3] == t.faces[j, (side + 1) % 3]
    assert len(seen) == n


def test_empty_input_retains_closed_genus_two_skeleton():
    t = get_bolza_delaunay(np.empty((0, 2)))
    assert len(t.input_vertices) == 0 and np.all(t.vertex_sources == -1)
    check_closed_genus_two(t)


def test_site_at_dummy_origin_and_duplicates_have_real_source():
    points = [[0, 0], [0.12, 0.31], [0, 0], [-0.4, 0.15], [0.12, 0.31]]
    t = get_bolza_delaunay(points)
    np.testing.assert_array_equal(t.input_vertices, [0, 1, 0, 2, 1])
    np.testing.assert_array_equal(t.vertex_sources[:3], [0, 1, 3])
    np.testing.assert_array_equal(t.vertices[t.input_vertices], points)
    assert np.all(t.vertex_sources[3:] == -1)
    check_closed_genus_two(t)


def test_real_sites_on_both_sides_of_periodic_seam():
    # 正相对面均有点，跨缝乃商空间上的边；不等于平面欧氏 Delaunay。
    angles = np.pi / 4 * np.arange(8)
    points = np.column_stack([0.60 * np.cos(angles), 0.60 * np.sin(angles)])
    t = get_bolza_delaunay(points)
    np.testing.assert_array_equal(t.vertices[t.input_vertices], points)
    assert np.any(np.linalg.norm(t.lifted_faces - t.vertices[t.faces], axis=-1) > 0.1)
    check_closed_genus_two(t)


@pytest.mark.parametrize("seed", [2, 12, 77])
def test_random_genus_two_preserves_exact_input_rows(seed):
    points = np.random.default_rng(seed).uniform(-0.38, 0.38, size=(32, 2))
    t = get_bolza_delaunay(points)
    np.testing.assert_array_equal(t.vertices[t.input_vertices], points)
    np.testing.assert_array_equal(t.vertex_sources[:len(points)], np.arange(len(points)))
    check_closed_genus_two(t)


@pytest.mark.parametrize("points", [
    [[0.95, 0]], [[1, 0]], [[-2e300, 0]], [[0.7, 0.6]],
    [[np.nan, 0]], [[0, np.inf]], [[0]], [[0, 0, 0]], np.zeros((4097, 2)),
])
def test_rejects_points_outside_fundamental_domain_or_bad_shape(points):
    with pytest.raises(ValueError):
        get_bolza_delaunay(points)
