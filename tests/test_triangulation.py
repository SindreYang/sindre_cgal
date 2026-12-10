import pytest
import numpy as np
from compas.geometry import Polygon
from compas.geometry import Translation
from sindre_cgal.triangulation import delaunay_triangulation
from sindre_cgal.triangulation import conforming_delaunay_triangulation
from sindre_cgal.triangulation import refined_delaunay_mesh


@pytest.fixture
def boundary_polygon():
    """Create a square boundary polygon."""
    return Polygon.from_sides_and_radius_xy(64, 4)


@pytest.fixture
def hole_polygons():
    """Create four circular holes in the boundary."""
    hole = Polygon.from_sides_and_radius_xy(128, 1)
    hole1 = hole.transformed(Translation.from_vector([2, 0, 0]))
    hole2 = hole.transformed(Translation.from_vector([-2, 0, 0]))
    hole3 = hole.transformed(Translation.from_vector([0, 2, 0]))
    hole4 = hole.transformed(Translation.from_vector([0, -2, 0]))
    return [hole1, hole2, hole3, hole4]


def test_delaunay_triangulation(boundary_polygon):
    """Test basic Delaunay triangulation of points."""
    points = np.array(boundary_polygon.points)
    F = delaunay_triangulation(points)

    assert isinstance(F, np.ndarray)
    assert F.shape[1] == 3  # triangles
    assert len(F) > 0


def test_conforming_delaunay_triangulation(boundary_polygon, hole_polygons):
    """Test constrained Delaunay triangulation with holes."""
    V, F = conforming_delaunay_triangulation(
        boundary_polygon,
        holes=hole_polygons,
    )

    assert isinstance(V, np.ndarray)
    assert isinstance(F, np.ndarray)
    assert V.shape[1] == 3  # 3D points
    assert F.shape[1] == 3  # triangles
    assert len(V) > 0
    assert len(F) > 0

    # Check that we have more vertices than the input due to conforming constraints
    input_points = len(boundary_polygon.points) + sum(len(h.points) for h in hole_polygons)
    assert len(V) >= input_points


def test_refined_delaunay_mesh(boundary_polygon, hole_polygons):
    """Test refined Delaunay mesh with quality constraints.

    Regression: on numpy>=2.4 with nanobind<2, this raised
    ``TypeError: incompatible function arguments`` despite correct dtypes.
    """
    maxlength = 0.5
    V, F = refined_delaunay_mesh(
        boundary_polygon,
        holes=hole_polygons,
        maxlength=maxlength,
        is_optimized=True,
    )

    assert isinstance(V, np.ndarray)
    assert isinstance(F, np.ndarray)
    assert V.shape[1] == 3  # 3D points
    assert F.shape[1] == 3  # triangles
    assert len(V) > 0
    assert len(F) > 0

    # Check refinement created more vertices than CDT
    V_cdt, _ = conforming_delaunay_triangulation(boundary_polygon, holes=hole_polygons)
    assert len(V) > len(V_cdt)

    # Check edge lengths
    edges = []
    for face in F:
        for i in range(3):
            edge = sorted([face[i], face[(i + 1) % 3]])
            if edge not in edges:
                edges.append(edge)

    for v1, v2 in edges:
        edge_length = np.linalg.norm(V[v1] - V[v2])
        assert edge_length <= maxlength * 1.1  # Allow 10% tolerance


@pytest.mark.parametrize("maxlength", [None, 0.6])
def test_refined_mesh_min_angle_affects_actual_geometry(maxlength):
    square = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    interior = np.array([[0.02, 0.45]])

    def min_triangle_angle(vertices, faces):
        triangles = vertices[faces]
        angles = []
        for i in range(3):
            a = triangles[:, (i + 1) % 3] - triangles[:, i]
            b = triangles[:, (i + 2) % 3] - triangles[:, i]
            dots = np.einsum("ij,ij->i", a, b)
            norms = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
            angles.append(np.rad2deg(np.arccos(np.clip(dots / norms, -1.0, 1.0))))
        return np.min(angles)

    vertices0, faces0 = refined_delaunay_mesh(square, points=interior, maxlength=maxlength, min_angle=0)
    vertices1, faces1 = refined_delaunay_mesh(square, points=interior, maxlength=maxlength, min_angle=19)
    if maxlength is None:
        assert min_triangle_angle(vertices0, faces0) < 19
    else:
        triangles = vertices1[faces1]
        lengths = np.linalg.norm(triangles - np.roll(triangles, 1, axis=1), axis=2)
        assert lengths.max() <= maxlength + 1e-8
    assert min_triangle_angle(vertices1, faces1) >= 19 - 1e-8


@pytest.mark.parametrize("angle", [-1, 21, float("nan"), float("inf")])
def test_refined_mesh_rejects_invalid_angle(angle):
    square = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    with pytest.raises(ValueError, match="min_angle"):
        refined_delaunay_mesh(square, min_angle=angle)
