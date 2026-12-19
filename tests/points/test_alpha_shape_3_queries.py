"""三维普通 Alpha 形状的原生实体、点、filtration 及区间回归。"""

import numpy as np
import pytest

from sindre_cgal.alpha_shape import AlphaClassification as C
from sindre_cgal.alpha_shape import AlphaShape3D

TET = np.vstack((np.zeros(3), np.eye(3)))


@pytest.mark.parametrize("weights", [None, [-1, -1, -1, -1]])
def test_point_and_entity_classifications(weights):
    s = AlphaShape3D(TET, weights=weights)
    shift = 0 if weights is None else 1
    assert s.classify_points([[0.1, 0.1, 0.1], [2, 2, 2]], 0.75 + shift).tolist() == [C.INTERIOR, C.EXTERIOR]
    for ids, critical in [([0], 0.0), ([0, 1], 0.25), ([0, 1, 2], 0.5)]:
        assert s.classify_simplices([ids], critical + shift).tolist() == [C.SINGULAR]
        assert s.classify_simplices([ids], 0.75 + shift).tolist() == [C.REGULAR]
    assert s.classify_simplices([[0, 1, 2, 3]], 0.5 + shift).tolist() == [C.EXTERIOR]
    assert s.classify_simplices([[0, 1, 2, 3]], 0.75 + shift).tolist() == [C.INTERIOR]
    with pytest.raises(ValueError, match="distinct"):
        s.classify_simplices([[0, 1, 1]], 2)


def test_native_solid_search_and_general_filtration():
    s = AlphaShape3D(TET)
    assert s.get_solid_component_count(0.5) == 0
    assert s.get_solid_component_count(0.75) == 1
    assert s.get_optimal_alpha(1) == pytest.approx(0.75)
    vertices, alpha = s.get_filtration()
    assert vertices.shape == (15, 5)
    assert np.bincount(vertices[:, 0]).tolist() == [4, 6, 4, 1]
    assert np.all(np.diff(alpha) >= 0)
    assert alpha[vertices[:, 0] == 3].tolist() == [0.75]
    for a in np.unique(alpha):
        assert np.all(np.diff(vertices[alpha == a, 0]) >= 0)


def test_native_status_distinguishes_edge_facet_and_unbounded_interval():
    s = AlphaShape3D(TET)
    edge, edge_flags = s.get_status_intervals([[0, 1]])
    facet, facet_flags = s.get_status_intervals([[0, 1, 2]])
    assert edge[0, 0] == pytest.approx(0.25)
    assert facet[0, 0] == pytest.approx(0.5)
    assert edge_flags.tolist() == facet_flags.tolist() == [[1, 1]]
    assert np.isnan(edge[0, 2]) and np.isnan(facet[0, 2])
    assert edge[0, 1] >= edge[0, 0] and facet[0, 1] >= facet[0, 0]
    with pytest.raises(ValueError, match="edge or facet"):
        s.get_status_intervals([[0]])
