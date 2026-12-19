"""验证球面剖分的原始索引、半球开口和径向退化。"""
import numpy as np
import pytest

from sindre_cgal.point_geometry import get_spherical_delaunay


def test_projected_octahedron():
    center = np.array([3., 5., -4.])
    axes = np.vstack([np.eye(3), -np.eye(3)])
    source = center + axes * np.arange(1, 7)[:, None]
    projected, solid, ghost = get_spherical_delaunay(source, center=center, radius=3)
    np.testing.assert_allclose(projected, center + 3 * axes)
    assert solid.shape == (8, 3)
    assert ghost.shape == (0, 3)
    assert set(solid.ravel()) == set(range(6))
    triangles = projected[solid] - center
    normals = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    assert np.all((normals * triangles[:, 0]).sum(axis=1) > 0)


def test_cap_reports_nonphysical_ghost_faces():
    coords = np.array([[0,0,2], [-2,-1,10], [-1,2,10], [2,1,10], [1,-2,10], [-1,0,10]])
    points, solid, ghost = get_spherical_delaunay(coords)
    np.testing.assert_allclose(np.linalg.norm(points, axis=1), 1)
    assert len(solid) > 0 and len(ghost) > 0
    assert set(solid.ravel()) == set(range(len(coords)))
    assert len(solid) + len(ghost) == 2 * len(coords) - 4
    assert not set(map(frozenset, solid)).intersection(map(frozenset, ghost))


@pytest.mark.parametrize("coords,kwargs", [
    ([[1,0,0], [0,1,0], [0,0,1]], {}),
    ([[1,0,0], [2,0,0], [0,1,0], [0,0,1]], {}),
    ([[0,0,0], [1,0,0], [0,1,0], [0,0,1]], {}),
    ([[1,0,0], [-1,0,0], [0,1,0], [0,-1,0]], {}),
    ([[1,0,0], [-1,0,0], [0,1,0], [0,0,1]], {"radius": 0}),
    ([[1,0,0], [-1,0,0], [0,1,0], [0,0,1]], {"center": [0, 0, np.inf]}),
])
def test_rejects_degenerate_or_invalid_input(coords, kwargs):
    with pytest.raises(ValueError):
        get_spherical_delaunay(coords, **kwargs)
