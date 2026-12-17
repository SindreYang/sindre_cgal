"""闭壳入口以外的一般 PLC、分区标签及原生句柄查询回归。"""

import numpy as np
import pytest

from sindre_cgal.constrained_plc import ConstrainedPLC

BASE = np.array([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [1, 1, 2]], dtype=float)


@pytest.mark.parametrize("kernel", ["inexact", "exact"])
def test_polygon_soup_open_nontriangular_constraints(kernel):
    plc = ConstrainedPLC(BASE, [[0, 1, 2, 3]], kernel=kernel)
    points, source = plc.get_vertices()
    assert set(source[source >= 0].tolist()) == set(range(len(BASE)))
    cells = plc.get_cells()
    assert cells.shape[1] == 4
    assert plc.is_valid() and plc.is_conforming()
    facets = plc.get_constrained_facets()
    assert len(facets.faces) == plc.get_constrained_facet_count() >= 2
    np.testing.assert_allclose(points[facets.faces][:, :, 2], 0)
    assert set(facets.patch_ids.tolist()) == {0}
    membership = [plc.get_facet_constraint(i, j) for i in range(len(cells)) for j in range(4)]
    assert (True, 0, 0) in membership and (False, -1, -1) in membership


def test_distinct_caller_patch_labels_are_not_raw_cgal_indices():
    plc = ConstrainedPLC(BASE, [[0, 1, 2], [0, 2, 3], [0, 1, 4]], patch_ids=[990, 990, 17])
    facets = plc.get_constrained_facets()
    assert set(zip(facets.constraint_ids, facets.patch_ids)) == {(0, 17), (1, 990)}
    assert plc.get_constrained_facet_count() >= 3
    with pytest.raises(ValueError, match="slot"):
        plc.get_facet_constraint(0, 4)


def test_reject_bad_polygon_nonplanar_patch_and_coplanar_point_set():
    with pytest.raises(ValueError, match="not simple"):
        ConstrainedPLC(BASE, [[0, 2, 1, 3]])
    with pytest.raises(ValueError, match="coplanar"):
        ConstrainedPLC(BASE, [[0, 1, 2], [0, 1, 4]], patch_ids=[1, 1])
    with pytest.raises(ValueError, match="three dimensions"):
        ConstrainedPLC(BASE[:4], [[0, 1, 2, 3]])
    with pytest.raises(ValueError, match="label"):
        ConstrainedPLC(BASE, [[0, 1, 2, 3]], patch_ids=[-1])
