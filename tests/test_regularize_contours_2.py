"""原生 CGAL 二维开放折线与闭合轮廓的方向正规化。"""
import numpy as np
import pytest

from compas_cgal.shape_regularization import regularize_contour_2d


def _rectangle():
    return np.array([[0.,0.],[3.,.05],[3.03,2.],[.02,1.99]])


def _signed_area(points):
    x,y=points.T
    return np.dot(x,np.roll(y,-1))-np.dot(y,np.roll(x,-1))


@pytest.mark.parametrize("method",["longest","multiple"])
def test_noisy_closed_rectangle_directions_snap(method):
    original=_rectangle()
    ring=np.vstack([original,original[:1]])
    copy=ring.copy()
    out=regularize_contour_2d(ring,max_offset=.08,method=method)
    assert len(out)==4 and out.dtype==np.float64 and _signed_area(out)>0
    e=np.roll(out,-1,axis=0)-out
    eu=e/np.linalg.norm(e,axis=1)[:,None]
    assert np.max(np.abs((eu*np.roll(eu,-1,axis=0)).sum(1)))<1e-12
    assert np.allclose(eu[0],-eu[2],atol=1e-12)
    assert np.allclose(eu[1],-eu[3],atol=1e-12)
    np.testing.assert_array_equal(ring,copy)


def test_open_contour_stays_open_and_becomes_orthogonal():
    original=np.array([[0.,0.],[3.,.035],[3.025,2.0],[5.,2.02]])
    out=regularize_contour_2d(original,closed=False,max_offset=.06,method="longest")
    assert len(out)==4 and not np.array_equal(out[0],out[-1])
    edges=np.diff(out,axis=0)
    assert np.max(np.abs((edges[:-1]*edges[1:]).sum(1)))<1e-12
    assert np.all(np.linalg.norm(out-original,axis=1)<.1)


def test_limits_do_not_silently_drop_all_candidate_directions():
    with pytest.raises(ValueError,match="principal length"):
        regularize_contour_2d(_rectangle(),max_offset=.1,min_edge_length=9)


@pytest.mark.parametrize("coords,kwargs,msg",[
    ([[0,0],[1,0]],{},"contour vertices"),
    ([[0,0],[1,1],[0,1],[1,0]],{},"self-intersect"),
    ([[0,0],[1,1],[0,1],[1,0]],{"closed":False},"self-intersect"),
    ([[0,0],[0,0],[1,1]],{"closed":False},"repeated"),
    ([[0,0],[1,0],[1,np.nan]],{},"finite"),
    ([[0,0],[1,0],[1,1]],{"method":"axis"},"method"),
    ([[0,0],[1,0],[1,1]],{"max_offset":-1},"offset"),
    ([[0,0],[1,0],[1,1]],{"max_angle":60},"angle"),
])
def test_reject_invalid_contours(coords,kwargs,msg):
    with pytest.raises(ValueError,match=msg):
        regularize_contour_2d(coords,**({"max_offset":.1}|kwargs))
