"""用解析几何核对精确谓词、最小包围体和拟合。"""
import numpy as np
import pytest

from compas_cgal.geometry_primitives import (
    fit_pointset_line, fit_pointset_plane, get_circumball_side,
    get_min_bounding_rectangle, get_min_enclosing_ball, get_orientation,
)

TRI = np.array([[0., 0.], [2., 0.], [0., 2.]])
TET = np.vstack((np.zeros(3), np.eye(3)))


@pytest.mark.parametrize("s", [TRI, TET])
def test_orientation_order_and_degenerate(s):
    flat = s.copy()
    flat[-1] = flat[-2]
    np.testing.assert_array_equal(get_orientation([[s,s[::-1] if len(s)==3 else s[[1,0,2,3]],flat]]), [[1,-1,0]])


def test_exact_tiny_orientation():
    assert get_orientation([[0,0],[1e-200,0],[0,1e-200]]) == 1


@pytest.mark.parametrize("s,inside,outside", [(TRI,[1,1],[3,3]), (TET,[0.5]*3,[2]*3)])
def test_ball_side_is_orientation_independent(s, inside, outside):
    probes = [inside, s[0], outside]
    np.testing.assert_array_equal(get_circumball_side(np.tile(s,(3,1,1)), probes), [1,0,-1])
    np.testing.assert_array_equal(get_circumball_side(np.tile(s[::-1],(3,1,1)), probes), [1,0,-1])


@pytest.mark.parametrize("s", [TRI, TET])
def test_degenerate_defining_ball_raises(s):
    x = s.copy()
    x[-1] = x[-2]
    with pytest.raises(ValueError):
        get_circumball_side(x, x[0])


def test_empty_predicates_and_invalid_query_shape():
    assert get_orientation(np.empty((0,3,2))).shape == (0,)
    with pytest.raises(ValueError):
        get_circumball_side(TRI, [0,0,0])


@pytest.mark.parametrize("d", [2,3])
def test_min_ball_two_extremes_and_duplicates(d):
    p = np.zeros((4,d))
    p[:,0] = [0,4,2,0]
    c,r = get_min_enclosing_ball(p)
    np.testing.assert_allclose(c, [2]+[0]*(d-1), atol=1e-12)
    assert r == pytest.approx(2)


@pytest.mark.parametrize("d", [2,3])
def test_single_point_ball(d):
    p = np.arange(d).reshape(1,d)
    c,r = get_min_enclosing_ball(p)
    np.testing.assert_allclose(c,p[0])
    assert r == 0


def test_cube_ball_encloses_all_points():
    from itertools import product
    p = np.array(list(product([-1.,1.], repeat=3))) + [12,9,-4]
    c,r = get_min_enclosing_ball(p)
    np.testing.assert_allclose(c,[12,9,-4],atol=1e-12)
    assert r == pytest.approx(np.sqrt(3))
    assert np.all(np.linalg.norm(p-c,axis=1) <= r+1e-15)


def test_minimum_area_rotated_rectangle():
    a = np.pi/7
    rot = np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
    p = np.array([[0,0],[3,0],[3,2],[0,2],[1,1]]) @ rot + [6,-2]
    q = get_min_bounding_rectangle(p)
    edges = np.roll(q,-1,axis=0)-q
    np.testing.assert_allclose(np.sort(np.linalg.norm(edges,axis=1)),[2,2,3,3])
    assert abs(np.dot(edges[0],edges[1])) < 1e-12


def test_line_fit_center_and_direction():
    t = np.arange(7.)
    p = t[:,None]*[1,2,3]+[3,7,5]
    c,v,q = fit_pointset_line(p)
    np.testing.assert_allclose(c,p.mean(axis=0))
    assert abs(v @ (np.array([1,2,3])/np.sqrt(14))) == pytest.approx(1)
    assert q == pytest.approx(1)


def test_plane_fit_center_and_normal():
    p = np.array([[0.,0.,4.],[2.,0.,6.],[0.,2.,4.],[2.,2.,6.]])
    c,n,q = fit_pointset_plane(p)
    np.testing.assert_allclose(c,p.mean(axis=0))
    np.testing.assert_allclose((p-c) @ n,0,atol=1e-12)
    assert np.linalg.norm(n) == pytest.approx(1)
    assert q == pytest.approx(1)


@pytest.mark.parametrize("fn,x", [
    (get_min_bounding_rectangle, [[0,0],[1,0],[2,0]]),
    (get_min_enclosing_ball, np.empty((0,2))),
    (fit_pointset_line, np.zeros((3,3))),
    (fit_pointset_plane, [[0,0,0],[1,0,0],[2,0,0]]),
    (get_orientation, [[0,0],[1,np.nan],[0,1]]),
])
def test_invalid_inputs(fn,x):
    with pytest.raises(ValueError):
        fn(x)
