"""保持原生内部点和两条对偶路径的三维半空间交集合同。"""

from itertools import product

import numpy as np
import pytest

from sindre_cgal.halfspace_projection import (
    get_halfspace_interior_point,
    get_halfspace_intersection,
)


def _box():
    return np.vstack((np.eye(3), -np.eye(3))), np.ones(6)


def _assert_closed_outward(vertices, faces, interior):
    triangles = vertices[faces]
    vectors = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    assert np.all(np.sum(vectors * (triangles[:, 0] - interior), axis=1) > 0)
    edges = np.sort(np.vstack((faces[:, (0, 1)], faces[:, (1, 2)], faces[:, (2, 0)])), axis=1)
    np.testing.assert_array_equal(np.unique(edges, axis=0, return_counts=True)[1], 2)


def test_native_lp_returns_verified_strict_point_or_none():
    normals, offsets = _box()
    inside = get_halfspace_interior_point(normals, offsets)
    assert inside is not None
    assert np.all(normals @ inside < offsets)
    offsets[[0, 3]] = 0
    assert get_halfspace_interior_point(normals, offsets) is None
    offsets[0] = -1
    assert get_halfspace_interior_point(normals, offsets) is None
    assert get_halfspace_interior_point(np.empty((0, 3)), []) is None
    with pytest.raises(ValueError, match="nonzero"):
        get_halfspace_interior_point(np.zeros((1, 3)), [0])


@pytest.mark.parametrize("method", ["dual", "explicit_dual"])
def test_native_intersection_with_redundant_planes(method):
    normals, offsets = _box()
    normals = np.vstack((normals, [2, 0, 0], [1, 1, 0]))
    offsets = np.r_[offsets, 2, 9]
    vertices, faces = get_halfspace_intersection(normals, offsets, method=method)
    assert vertices.dtype == np.float64 and faces.dtype == np.int32
    assert set(map(tuple, vertices)) == set(product([-1, 1], repeat=3))
    assert faces.shape == (12, 3)
    _assert_closed_outward(vertices, faces, np.zeros(3))


@pytest.mark.parametrize("method", ["dual", "explicit_dual"])
def test_dual_welds_exact_duplicate_vertices_for_nonsimplicial_polar(method):
    normals = np.array(list(product([-1, 1], repeat=3)))
    vertices, faces = get_halfspace_intersection(
        normals, np.ones(8), interior=[0, 0, 0], method=method,
    )
    expected = set(map(tuple, np.vstack((np.eye(3), -np.eye(3)))))
    assert set(map(tuple, vertices)) == expected
    assert vertices.shape == (6, 3) and faces.shape == (8, 3)
    _assert_closed_outward(vertices, faces, np.zeros(3))


@pytest.mark.parametrize("method", ["dual", "explicit_dual"])
def test_native_dual_rejects_unbounded_infeasible_and_invalid_interior(method):
    normals, offsets = _box()
    with pytest.raises(ValueError, match="bounded"):
        get_halfspace_intersection(normals[:-1], offsets[:-1], interior=[0, 0, 0], method=method)
    with pytest.raises(ValueError, match="strict"):
        get_halfspace_intersection(normals, offsets, interior=[1, 0, 0], method=method)
    offsets[[0, 3]] = 0
    with pytest.raises(ValueError, match="strict"):
        get_halfspace_intersection(normals, offsets, method=method)
    offsets[0] = -1
    with pytest.raises(ValueError, match="strict"):
        get_halfspace_intersection(normals, offsets, method=method)


def test_invalid_shapes_and_method_are_not_substituted():
    normals, offsets = _box()
    with pytest.raises(ValueError, match="Expected real"):
        get_halfspace_intersection(normals, offsets.reshape(6, 1))
    with pytest.raises(ValueError, match="dual or explicit_dual"):
        get_halfspace_intersection(normals, offsets, method="approximate")
    with pytest.raises(ValueError, match="finite"):
        get_halfspace_intersection(normals, offsets, interior=[0, 0, np.nan])
