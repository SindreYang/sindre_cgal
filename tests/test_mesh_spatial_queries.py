import numpy as np
import pytest

from sindre_cgal.spatial import ClosedMeshClassifier, get_mesh_hausdorff_distance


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
