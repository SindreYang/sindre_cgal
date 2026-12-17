from concurrent.futures import ThreadPoolExecutor
from time import monotonic, sleep

import numpy as np
import pytest

from sindre_cgal.shape_ransac import (
    PreparedRansac, RansacCancellation, RansacCancelledError,
    detect_pointset_shapes_ransac,
)


def _scene():
    x,y=np.meshgrid(np.linspace(-1,1,15),np.linspace(-1,1,17),indexing="ij")
    exact=np.column_stack((x.ravel(),y.ravel(),np.full(x.size,2.0)))
    noisy=exact.copy()
    noisy[:,2]+=np.linspace(-.035,.035,len(noisy))
    p=np.vstack((exact,noisy+[4,0,.13]))
    n=np.tile([0.,0.,1.],(len(p),1))
    order=np.random.default_rng(43).permutation(len(p))
    return p[order],n[order]


def test_preprocessed_session_reuses_native_index_and_seeded_sample_order():
    p,n=_scene()
    original_p,original_n=p.copy(),n.copy()
    session=PreparedRansac(p,n,models="plane",seed=17)
    assert session.get_diagnostics()=={
        "prepared":False,"preprocess_runs":0,"completed_runs":0,"point_count":len(p)
    }
    p[:]=999.
    n[:]=0.
    for eps,threshold in ((.001,.3),(.02,.16),(.001,.3)):
        options=dict(epsilon=eps,cluster_epsilon=threshold,min_points=40,query_points=[[0,0,2.1]])
        old=detect_pointset_shapes_ransac(original_p,original_n,models="plane",seed=17,**options)
        received=session.detect(**options)
        assert len(received[1])==len(old[1]) and len(old[1])>=1
        np.testing.assert_array_equal(received[0],old[0])
        np.testing.assert_array_equal(received[2],old[2])
        for a,b in zip(received[1],old[1]):
            np.testing.assert_array_equal(a.normal,b.normal)
            assert a.offset==b.offset
    assert session.get_diagnostics()=={
        "prepared":True,"preprocess_runs":1,"completed_runs":3,"point_count":len(p)
    }


def test_precancelled_call_never_touches_cached_index_or_returns_partial_labels():
    p,n=_scene()
    opts=dict(epsilon=.001,cluster_epsilon=.42,min_points=20)
    session=PreparedRansac(p,n,models="plane")
    token=RansacCancellation()
    token.request_cancel()
    with pytest.raises(RansacCancelledError):
        session.detect(cancel=token,**opts)
    with pytest.raises(RansacCancelledError):
        detect_pointset_shapes_ransac(p,n,models="plane",cancel=token,**opts)
    assert session.get_diagnostics()["preprocess_runs"]==0
    assert token.get_status()=={"requested":True,"active":False,"assigned_fraction":0.,"checkpoints":0}

    other=RansacCancellation()
    labels,models=session.detect(cancel=other,**opts)
    assert len(models)>0 and len(labels)==len(p)
    status=other.get_status()
    assert status["checkpoints"]>0 and not status["active"] and not status["requested"]
    assert 0<=status["assigned_fraction"]<=1
    with pytest.raises(RansacCancelledError):
        session.detect(cancel=token,**opts)
    assert session.get_diagnostics()["prepared"]
    assert session.get_diagnostics()["preprocess_runs"]==1


def test_cancel_active_native_search_and_rebuild_on_next_call():
    token=RansacCancellation()
    if not token.supports_threaded_cancellation:
        pytest.skip("This CGAL build keeps the GIL during RANSAC")
    # Deliberately no well-supported plane. A very low stop probability
    # keeps the native candidate loop active long enough to request stop.
    p=np.random.default_rng(95).uniform(-1,1,size=(25000,3))
    n=np.tile([0.,0.,1.],(len(p),1))
    session=PreparedRansac(p,n,models="plane",seed=31)
    options=dict(epsilon=1e-7,cluster_epsilon=.001,normal_angle=90.0)
    with ThreadPoolExecutor(max_workers=1) as pool:
        job=pool.submit(session.detect,cancel=token,min_points=12,probability=1e-12,**options)
        deadline=monotonic()+15.0
        while not job.done() and not token.get_status()["checkpoints"] and monotonic()<deadline:
            sleep(.001)
        reached=token.get_status()["checkpoints"]>0
        token.request_cancel()
        with pytest.raises(RansacCancelledError):
            job.result(timeout=15.)
    assert reached, "The test must interrupt native candidate detection, not only preflight"
    assert not session.get_diagnostics()["prepared"]
    assert session.get_diagnostics()["preprocess_runs"]==1
    labels,models=session.detect(min_points=len(p),probability=.95,**options)
    assert not models
    np.testing.assert_array_equal(labels,-1)
    assert session.get_diagnostics()["preprocess_runs"]==2
