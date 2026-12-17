"""原生二维 Voronoi 适配器策略、动态插点、共享图结构和半边环。"""

import numpy as np

from sindre_cgal.apollonius import ApolloniusGraph2
from sindre_cgal.segment_delaunay import SegmentDelaunayGraph2
from sindre_cgal.triangulation import RegularTriangulation2
from sindre_cgal.voronoi_2 import EditableVoronoi2


SQUARE = [[0, 0], [4, 0], [4, 4], [0, 4]]


def _connectivity(topology):
    h, f = topology.halfedges, topology.faces
    ids = np.arange(len(h))
    np.testing.assert_array_equal(h[h[:, 2], 2], ids)
    np.testing.assert_array_equal(h[h[:, 3], 4], ids)
    np.testing.assert_array_equal(h[h[:, 4], 3], ids)
    assert np.all(h[:, 5] >= 0) and np.all(h[:, 5] < len(f))
    assert set(h[:, :2].ravel()) <= set(range(len(topology.vertices))) | {-1}


def test_identity_policy_preserves_true_coincident_topology():
    cached = EditableVoronoi2(SQUARE)
    uncached = EditableVoronoi2(SQUARE, policy="uncached")
    identity = EditableVoronoi2(SQUARE, policy="identity")
    for model in (cached, uncached, identity):
        assert model.is_valid()
        _connectivity(model.get_topology())
    assert len(cached.get_topology().vertices) == len(uncached.get_topology().vertices) == 1
    raw = identity.get_topology()
    assert len(raw.vertices) == 2 and np.array_equal(raw.vertices[0], raw.vertices[1])
    assert len(raw.halfedges) > len(cached.get_topology().halfedges)


def test_voronoi_live_insertion_and_nonpersistent_topology_indexing():
    state = EditableVoronoi2(SQUARE + [SQUARE[0]])
    expected = [0, 1, 2, 3, 0]
    assert state.get_representatives().tolist() == expected
    before = state.get_topology()
    assert state.insert([2, 2]) == 5
    assert state.insert([2, 2]) == 5
    after = state.get_topology()
    assert len(after.faces) == 5 and len(before.faces) == 4 and state.is_valid()
    loc, _, sites = state.locate([[2, 2]])
    assert list(loc) == [2] and list(sites) == [5]
    _connectivity(after)


def test_accept_actual_regular_and_apollonius_dual_graphs_not_euclidean_power_alias():
    xy = np.asarray([[0, 0], [4, 0], [0, 4]])
    weights = np.asarray([0.0, 1.0, 0.0])
    power = RegularTriangulation2(xy, weights).get_voronoi_topology()
    additive = ApolloniusGraph2(np.c_[xy, weights]).get_voronoi_topology()
    _connectivity(power)
    _connectivity(additive)
    assert set(power.faces[:, 0]) == set(additive.faces[:, 0]) == {0, 1, 2}
    np.testing.assert_allclose(power.vertices, [[1.875, 2]])
    assert not np.allclose(additive.vertices, power.vertices)


def test_mixed_segment_adapter_uses_original_graph_sites_and_cycles():
    graph = SegmentDelaunayGraph2([[1, 2], [5, 3]], [[[0, 0], [4, 0]]])
    site_rows, _, _ = graph.get_sites()
    topology = graph.get_voronoi_topology()
    _connectivity(topology)
    assert len(topology.halfedges) > 0
    assert set(topology.faces[:, 0]) <= set(range(len(site_rows)))
    assert any(np.all(site_rows[topology.faces[:, 0]] == [0, 0, 4, 0], axis=1))
