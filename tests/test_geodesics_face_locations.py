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



def test_native_continuous_distance_without_path_and_disconnected_target():
    triangle = [[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]]
    solver = ExactGeodesicSolver((np.array(triangle + triangle), np.array([[1,2,0],[4,5,3]])))
    source = (0,[.2,.1,.7])
    target = (0,[.45,.25,.30])
    d, ids = solver.get_distances_from_face_locations([source],[target,(1,target[1]),source])
    np.testing.assert_allclose(d[[0,2]],[np.hypot(.25,.15),0.],atol=1e-12)
    assert np.isposinf(d[1])
    np.testing.assert_array_equal(ids,[0,-1,0])


def test_vertex_subset_retains_order_duplicates_and_unreachable_ids():
    left = [[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]]
    vertices = np.vstack([left,np.asarray(left)+4])
    solver = ExactGeodesicSolver((vertices,[[0,1,2],[3,4,5]]))
    d, ids = solver.get_distances_to_vertices([2,4,1,2,0],sources=[0])
    np.testing.assert_allclose(d,[1.,np.inf,1.,1.,0.])
    np.testing.assert_array_equal(ids,[0,-1,0,0,0])
    for bad in ([True],[np.uint64(2**63)],[1.5],[6]):
        with pytest.raises(ValueError,match="integer|range"):
            solver.get_distances_to_vertices(bad,sources=[0])


def test_native_simplex_visitor_reconstructs_directed_crossing():
    v = np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[1.,1.,0.]])
    f = np.array([[1,2,0],[2,1,3]])
    solver = ExactGeodesicSolver((v,f))
    src, tgt = (0,[.2,.1,.7]), (1,[.2,.3,.5])
    paths,d,ids = solver.get_shortest_path_simplices_from_face_locations([src],[tgt])
    face_end, halfedge, face_start = paths[0]
    assert face_end[:2]==("face",1) and face_start[:2]==("face",0)
    np.testing.assert_allclose(face_end[2],tgt[1],atol=1e-12)
    np.testing.assert_allclose(face_start[2],src[1],atol=1e-12)
    kind,h,a,b,t = halfedge
    assert kind=="halfedge" and h>=0 and {a,b}=={1,2} and 0<t<1
    np.testing.assert_allclose(v[a]*(1-t)+v[b]*t,[.55,.45,0.],atol=1e-12)
    np.testing.assert_allclose(d,[np.sqrt(.72)],atol=1e-12)
    np.testing.assert_array_equal(ids,[0])
    source_id = solver.add_vertex_sources([0])[0]
    paths,d,ids = solver.get_shortest_path_simplices_to_vertices([2])
    assert paths[0][0]==("vertex",2) and d[0]==pytest.approx(1.) and ids[0]==source_id


def test_face_location_queries_share_native_face_id_and_barycentric_order():
    triangle = np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]])
    v = np.vstack([triangle,triangle+[0,0,1]])
    f = np.array([[1,2,0],[5,3,4]])
    solver = ExactGeodesicSolver((v,f))
    got,w = solver.get_face_locations([[.2,.3,.85],[.25,.2,-.1]])
    np.testing.assert_array_equal(got,[1,0])
    np.testing.assert_allclose(w,[[.3,.5,.2],[.25,.2,.55]],atol=1e-12)
    np.testing.assert_allclose(np.einsum("ni,nij->nj",w,v[f[got]]),
                               [[.2,.3,1.],[.25,.2,0.]],atol=1e-12)

    fids,bary = solver.get_ray_face_locations([[.2,.3,2.],[.2,.3,-1.],[2.,2.,2.]],
                                                [[0,0,-1],[0,0,1],[0,0,-1]])
    np.testing.assert_array_equal(fids,[1,0,-1])
    np.testing.assert_allclose(bary[:2],[[.3,.5,.2],[.2,.3,.5]],atol=1e-12)
    assert np.isnan(bary[2]).all()
    with pytest.raises(ValueError,match="direction"):
        solver.get_ray_face_locations([[0.,0.,1.]],[[0.,0.,0.]])

    single = ExactGeodesicSolver((triangle,[[0,1,2]]))
    face,weights = single.get_ray_face_locations([[-1.,.2,0.]],[[1.,0.,0.]])
    np.testing.assert_array_equal(face,[-1])
    assert np.isnan(weights).all()


def test_source_edits_are_stable_across_native_rebuild_and_legacy_switch():
    v = np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[1.,1.,0.]])
    solver = ExactGeodesicSolver((v,[[0,1,2],[2,1,3]]))
    a,b = solver.add_vertex_sources([0,3])
    d,ids = solver.get_distances_to_vertices([0,3,0])
    np.testing.assert_array_equal(d,0)
    np.testing.assert_array_equal(ids,[a,b,a])
    c = solver.add_face_sources([(0,[.5,.2,.3])])[0]
    assert c not in (a,b)
    d,ids = solver.get_distances_to_face_locations([(0,[.5,.2,.3])])
    assert d[0]==pytest.approx(0.,abs=1e-12) and ids[0]==c
    # 经过一轮真正的波前重建后再删旧 ID，不能复用失效的迭代器。
    solver.remove_sources([a,c])
    np.testing.assert_array_equal(solver.get_source_ids(),[b])
    d,ids = solver.get_distances_to_vertices([0,3])
    np.testing.assert_allclose(d,[np.sqrt(2.),0.],atol=1e-12)
    np.testing.assert_array_equal(ids,[b,b])
    with pytest.raises(ValueError,match="Unknown"):
        solver.remove_sources([b,a])
    np.testing.assert_array_equal(solver.get_source_ids(),[b])
    solver.solve([0])
    assert len(solver.get_source_ids())==0
    d,ids = solver.get_distances_to_vertices([3])
    assert d[0]==pytest.approx(np.sqrt(2.)) and ids[0]==0
    solver.clear_sources()
    with pytest.raises(ValueError,match="active geodesic sources"):
        solver.get_distances_to_vertices([3])
