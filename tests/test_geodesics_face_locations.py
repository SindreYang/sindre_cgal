"""显式面位置最短路径的原生接口回归。"""

import numpy as np
import pytest

from sindre_cgal import _geodesics
from sindre_cgal import _types_std
from sindre_cgal.geodesics import ExactGeodesicSolver


def test_asymmetric_face_weights_follow_input_corner_order():
    vertices = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]])
    faces = np.array([[1, 2, 0], [2, 1, 3]])
    source = np.array([0.2, 0.1, 0.7])
    target = np.array([0.2, 0.3, 0.5])
    for shift in (0, 1, 2):
        solver = ExactGeodesicSolver((vertices, np.roll(faces, shift, axis=1)))
        paths, distances, source_ids = solver.get_shortest_paths_from_face_locations(
            [(0, np.roll(source, shift))], [(1, np.roll(target, shift))]
        )
        np.testing.assert_allclose(paths[0], [[0.8, 0.7, 0.0], [0.55, 0.45, 0.0], [0.2, 0.1, 0.0]], atol=1e-12)
        np.testing.assert_allclose(distances, [np.sqrt(0.72)], atol=1e-12)
        np.testing.assert_array_equal(source_ids, [0])


def test_coincident_disconnected_faces_keep_their_identity():
    triangle = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
    solver = ExactGeodesicSolver((np.array(triangle + triangle), np.array([[0, 1, 2], [3, 4, 5]])))
    source = [0.5, 0.25, 0.25]
    target = [0.25, 0.5, 0.25]
    paths, distances, source_ids = solver.get_shortest_paths_from_face_locations(
        [(1, source)], [(0, target), (1, target)]
    )
    assert paths[0].shape == (0, 3)
    assert np.isposinf(distances[0])
    assert source_ids[0] == -1
    np.testing.assert_allclose(paths[1][[0, -1]], [[0.5, 0.25, 0.0], [0.25, 0.25, 0.0]], atol=1e-12)
    assert distances[1] == pytest.approx(0.25)
    assert source_ids[1] == 0
    _, _, source_ids = solver.get_shortest_paths_from_face_locations(
        [(0, source), (1, source)], [(1, target), (0, target)]
    )
    np.testing.assert_array_equal(source_ids, [1, 0])


def test_exact_zero_weights_on_vertex_and_edge():
    vertices = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]])
    solver = ExactGeodesicSolver((vertices, np.array([[1, 2, 0]])))
    paths, distances, source_ids = solver.get_shortest_paths_from_face_locations(
        [(np.int64(0), [0.0, 0.0, 1.0])], [(0, [0.6, 0.4, 0.0])]
    )
    np.testing.assert_allclose(paths[0][[0, -1]], [[1.2, 0.8, 0.0], [0.0, 0.0, 0.0]], atol=1e-12)
    assert distances[0] == pytest.approx(np.hypot(1.2, 0.8))
    assert source_ids[0] == 0
    paths, distances, source_ids = solver.get_shortest_paths_from_face_locations(
        [(0, [0.6, 0.4, 0.0])], [(0, [0.0, 0.0, 1.0])]
    )
    np.testing.assert_allclose(paths[0][[0, -1]], [[0.0, 0.0, 0.0], [1.2, 0.8, 0.0]], atol=1e-12)
    assert distances[0] == pytest.approx(np.hypot(1.2, 0.8))
    assert source_ids[0] == 0


@pytest.mark.parametrize(
    "location",
    [
        (True, [0.5, 0.25, 0.25]),
        (0.0, [0.5, 0.25, 0.25]),
        (np.uint64(2**63), [0.5, 0.25, 0.25]),
        (1, [0.5, 0.25, 0.25]),
        (0, [0.4, 0.4, 0.4]),
        (0, [-0.1, 0.6, 0.5]),
        (0, [0.5, np.nan, 0.5]),
        (0, [0.5, np.inf, 0.5]),
        (0, [0.5, 0.5]),
        (0, [0.5, 0.5, 1j]),
    ],
)
def test_invalid_face_locations_raise_before_native_query(location):
    vertices = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    solver = ExactGeodesicSolver((vertices, np.array([[0, 1, 2]])))
    good = (0, [0.5, 0.25, 0.25])
    with pytest.raises(ValueError):
        solver.get_shortest_paths_from_face_locations([good], [location])


def test_degenerate_triangle_rejected_even_outside_selected_faces():
    square = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
    line = [[3.0, 0.0, 0.0], [4.0, 0.0, 0.0], [5.0, 0.0, 0.0]]
    solver = ExactGeodesicSolver((np.array(square + line), np.array([[0, 1, 2], [3, 4, 5]])))
    location = (0, [0.5, 0.25, 0.25])
    with pytest.raises(ValueError, match="degenerate"):
        solver.get_shortest_paths_from_face_locations([location], [location])


def test_empty_batches_follow_path_query_contract():
    vertices = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    solver = ExactGeodesicSolver((vertices, np.array([[0, 1, 2]])))
    location = (0, [0.5, 0.25, 0.25])
    with pytest.raises(ValueError, match="source"):
        solver.get_shortest_paths_from_face_locations([], [location])
    paths, distances, source_ids = solver.get_shortest_paths_from_face_locations([location], [])
    assert paths == []
    assert distances.shape == source_ids.shape == (0,)


def test_face_row_order_is_captured_at_solver_creation():
    vertices = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    faces = np.array([[1, 2, 0]], dtype=np.int32)
    solver = ExactGeodesicSolver((vertices, faces))
    faces[0] = [0, 1, 2]
    paths, distances, _ = solver.get_shortest_paths_from_face_locations(
        [(0, [0.2, 0.1, 0.7])], [(0, [0.4, 0.25, 0.35])]
    )
    np.testing.assert_allclose(paths[0][[0, -1]], [[0.4, 0.25, 0.0], [0.2, 0.1, 0.0]], atol=1e-12)
    assert distances[0] == pytest.approx(0.25)


def test_native_path_batches_preserve_registered_vector_representation():
    vertices = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    faces = np.array([[0, 1, 2]], dtype=np.int32)
    solver = _geodesics.ExactGeodesicSolver(vertices, faces)
    ids = _types_std.VectorInt([0])
    targets = _types_std.VectorInt([1])
    legacy_paths, legacy_distances, _ = solver.paths(ids, targets)
    new_paths, new_distances, _ = solver.paths_from_face_locations(
        [(0, [0, 1, 2], [1.0, 0.0, 0.0])], [(0, [0, 1, 2], [0.0, 1.0, 0.0])]
    )
    assert isinstance(legacy_paths, _types_std.VectorRowMatrixXd)
    assert isinstance(new_paths, _types_std.VectorRowMatrixXd)
    np.testing.assert_allclose(new_distances, legacy_distances, atol=1e-12)
