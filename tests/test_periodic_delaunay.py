"""验证原生周期剖分的展开体积、等价面配对和跨边界拓扑。"""
from collections import Counter
from math import factorial

import numpy as np
import pytest

from sindre_cgal.point_geometry import get_periodic_delaunay


def face_key(ids, coords):
    vertices = [(int(i), tuple(c)) for i,c in zip(ids,coords)]
    anchor = np.array(min(vertices)[1])
    return tuple(sorted((i,tuple(np.array(c)-anchor)) for i,c in vertices))


@pytest.mark.parametrize("dim,n", [(2,1),(2,25),(3,1),(3,30)])
def test_periodic_cell_tile(dim,n):
    p = np.random.default_rng(34).uniform(0,1,(n,dim))
    ids, shifts = get_periodic_delaunay(p)
    assert ids.shape == (len(ids),dim+1) and shifts.shape == (len(ids),dim+1,dim)
    assert shifts.dtype.kind == "i" and np.any(shifts != 0)
    assert set(ids.ravel()) == set(range(n))
    x = p[ids]+shifts
    signed = np.linalg.det(x[:,1:]-x[:,:1])/factorial(dim)
    assert (signed > 0).all()
    assert signed.sum() == pytest.approx(1.0,abs=1e-12)
    faces = Counter()
    for row, offsets in zip(ids,shifts):
        for k in range(dim+1):
            faces[face_key(np.delete(row,k),np.delete(offsets,k,axis=0))]+=1
    assert set(faces.values()) == {2}


@pytest.mark.parametrize("dim", [2,3])
def test_exact_translated_domain(dim):
    p = np.random.default_rng(8).integers(0,32,(21,dim))/32
    origin = np.arange(dim,dtype=float)-3.
    base_ids,base_shifts=get_periodic_delaunay(p)
    ids,shifts=get_periodic_delaunay(origin+2*p,period=2,origin=origin)
    assert {face_key(a,b) for a,b in zip(ids,shifts)}=={face_key(a,b) for a,b in zip(base_ids,base_shifts)}


@pytest.mark.parametrize("dim", [2,3])
def test_rejects_invalid_cell_inputs(dim):
    with pytest.raises(ValueError,match="Duplicate"):
        get_periodic_delaunay(np.zeros((2,dim)))
    with pytest.raises(ValueError,match="outside"):
        get_periodic_delaunay(np.ones((1,dim)))
    with pytest.raises(ValueError):
        get_periodic_delaunay(np.empty((0,dim)))
    with pytest.raises(ValueError):
        get_periodic_delaunay(np.zeros((1,dim)),period=0)
