import numpy as np
import pytest

from sindre_cgal.spatial import ClosedMeshClassifier
from sindre_cgal.spatial import get_mesh_hausdorff_distance
from sindre_cgal.spatial import is_mesh_hausdorff_distance_larger


V = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
F = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]


def test_closed_mesh_inside_boundary_and_outside():
    classifier = ClosedMeshClassifier(V, F)
    assert classifier.classify([[.1, .1, .1], [.2, .2, 0], [1, 1, 1], V[0]]).tolist() == [1, 0, -1, 0]


def test_classifier_rejects_open_surface():
    with pytest.raises(ValueError, match="closed"):
        ClosedMeshClassifier(V, F[:-1])


def test_hausdorff_between_parallel_triangles():
    a = np.array(V[:3])
    b = a + [0, 0, 2]
    assert get_mesh_hausdorff_distance((a, [[0, 1, 2]]), (b, [[0, 1, 2]]),
                                       error_bound=.005) == pytest.approx(2, abs=.005)


def test_hausdorff_direction_contained_triangle():
    a = np.array(V[:3], dtype=float)
    b = a * .5
    faces = [[0, 1, 2]]
    assert get_mesh_hausdorff_distance((b, faces), (a, faces), error_bound=.005,
                                       symmetric=False) == pytest.approx(0, abs=.005)
    assert get_mesh_hausdorff_distance((b, faces), (a, faces),
                                       error_bound=.005) == pytest.approx(.5, abs=.005)


@pytest.mark.parametrize("error_bound", [0, -1, np.inf])
def test_hausdorff_rejects_bad_error_bound(error_bound):
    with pytest.raises(ValueError, match="error_bound"):
        get_mesh_hausdorff_distance((V, F), (V, F), error_bound=error_bound)


@pytest.mark.parametrize("symmetric", [False, True])
def test_hausdorff_threshold_parallel_triangles(symmetric):
    vertices = np.array(V[:3], dtype=float)
    faces = [[0, 1, 2]]
    a = (vertices, faces)
    b = (vertices + [0, 0, 2], faces)
    assert is_mesh_hausdorff_distance_larger(
        a, b, distance_bound=1.5, error_bound=.005, symmetric=symmetric,
    ) is True
    assert is_mesh_hausdorff_distance_larger(
        a, b, distance_bound=2.5, error_bound=.005, symmetric=symmetric,
    ) is False
    assert is_mesh_hausdorff_distance_larger(
        a, a, distance_bound=.1, error_bound=.005, symmetric=symmetric,
    ) is False


def test_hausdorff_threshold_distinguishes_directions():
    vertices = np.array(V[:3], dtype=float)
    faces = [[0, 1, 2]]
    outer = (vertices, faces)
    inner = (vertices * .5, faces)
    assert is_mesh_hausdorff_distance_larger(
        inner, outer, distance_bound=.25, error_bound=.005, symmetric=False,
    ) is False
    assert is_mesh_hausdorff_distance_larger(
        outer, inner, distance_bound=.25, error_bound=.005, symmetric=False,
    ) is True
    assert is_mesh_hausdorff_distance_larger(
        inner, outer, distance_bound=.25, error_bound=.005,
    ) is True


@pytest.mark.parametrize("distance_bound", [0, -1, np.nan, np.inf, 1e-250, 1e250])
def test_hausdorff_threshold_rejects_bad_distance_bound(distance_bound):
    with pytest.raises(ValueError, match="distance_bound"):
        is_mesh_hausdorff_distance_larger((V, F), (V, F), distance_bound=distance_bound, error_bound=.005)


@pytest.mark.parametrize("error_bound", [0, -1, np.nan, np.inf, 1e-250, 1e250])
def test_hausdorff_threshold_rejects_bad_error_bound(error_bound):
    with pytest.raises(ValueError, match="error_bound"):
        is_mesh_hausdorff_distance_larger((V, F), (V, F), distance_bound=.25, error_bound=error_bound)


@pytest.mark.parametrize(("faces", "error"), [
    (np.empty((0, 3), dtype=int), "nonempty"),
    ([[0, 0, 1]], "[Dd]egenerate"),
])
def test_hausdorff_threshold_rejects_invalid_surfaces(faces, error):
    with pytest.raises(ValueError, match=error):
        is_mesh_hausdorff_distance_larger((V, F), (V, faces), distance_bound=.25, error_bound=.005)


def test_hausdorff_threshold_scaled_coordinate_units():
    vertices = np.array(V[:3], dtype=float) * 10
    a = (vertices, [[0, 1, 2]])
    b = (vertices + [0, 0, 20], [[0, 1, 2]])
    assert is_mesh_hausdorff_distance_larger(a, b, distance_bound=15, error_bound=0.05)
    assert not is_mesh_hausdorff_distance_larger(a, b, distance_bound=25, error_bound=0.05)
