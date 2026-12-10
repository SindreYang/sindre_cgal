"""凸包最近距离与支撑/见证，含低秩、高维和相交。"""
from itertools import product

import numpy as np
import pytest

from sindre_cgal.geometry_primitives import get_convex_hull_distance


@pytest.mark.parametrize("dim",[1,2,3,4])
def test_disjoint_analytic_boxes(dim):
    a=np.array(list(product((0,1),repeat=dim)),dtype=float)
    b=a+2
    d,p,q,s,t=get_convex_hull_distance(a,b)
    assert d == pytest.approx(dim)
    np.testing.assert_allclose(p,1)
    np.testing.assert_allclose(q,2)
    assert 0 <= min(s) <= max(s) < len(a)
    assert 0 <= min(t) <= max(t) < len(b)


def test_crossing_segments_without_shared_vertices():
    d,p,q,s,t=get_convex_hull_distance([[0,0],[4,4]],[[0,4],[4,0]])
    assert d==0
    np.testing.assert_allclose(p,[2,2])
    np.testing.assert_allclose(q,p)
    assert set(s)==set(t)=={0,1}


def test_segment_and_point_closest_in_interior():
    d,p,q,s,t=get_convex_hull_distance([[0,0,0],[4,0,0]],[[2,3,1]])
    assert d==10
    np.testing.assert_allclose(p,[2,0,0])
    np.testing.assert_allclose(q,[2,3,1])
    assert set(s)=={0,1} and set(t)=={0}


@pytest.mark.parametrize("left,right",[
    (np.empty((0,2)),[[1,2]]), ([[1,2]],[[1,2,3]]), ([[0,np.nan]],[[2,2]])
])
def test_invalid_convex_inputs(left,right):
    with pytest.raises(ValueError):
        get_convex_hull_distance(left,right)
