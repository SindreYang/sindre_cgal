"""原生曲率奇点分类、闭环回索与边界保护。"""
import numpy as np
import pytest

from sindre_cgal.surface_ridges import UmbilicType, get_surface_umbilics


def disk(sign):
    n=16
    theta=np.linspace(0,2*np.pi,n,endpoint=False)
    radial=np.column_stack((np.cos(theta),np.sin(theta),np.zeros(n)))
    vertices=np.vstack((np.zeros((1,3)),radial,6*radial))
    faces=[]
    for i in range(n):
        j=(i+1)%n
        a,b=1+i,1+j
        ao,bo=1+n+i,1+n+j
        faces.extend([[0,a,b],[b,a,ao],[b,ao,bo]])
    angles=np.r_[0.,theta/2.,theta/2.]*sign
    d1=np.column_stack((np.cos(angles),np.sin(angles),np.zeros(len(angles))))
    d2=np.column_stack((-np.sin(angles),np.cos(angles),np.zeros(len(angles))))
    k=np.column_stack((np.r_[1.,np.full(2*n,2.)],np.ones(len(angles))))
    return (vertices,np.asarray(faces,int)),k,d1,d2


@pytest.mark.parametrize("sign", [-1.,1.])
def test_native_umbilic_original_row_and_contour(sign):
    mesh,k,d1,d2=disk(sign)
    ids,xyz,kind,offsets,ring=get_surface_umbilics(mesh,k,d1,d2,patch_size=1.)
    assert ids.tolist()==[0] and kind[0] in (UmbilicType.ELLIPTIC,UmbilicType.HYPERBOLIC)
    assert (kind[0]==UmbilicType.ELLIPTIC)==(sign>0.)
    np.testing.assert_array_equal(xyz,mesh[0][ids])
    assert offsets.tolist()==[0,16]
    assert set(ring.ravel())==set(range(1,17))
    np.testing.assert_array_equal(ring[:,1],np.roll(ring[:,0],-1))


def test_flat_direct_field_and_invalid_patch():
    mesh,k,d1,d2=disk(0.)
    ids,xyz,kind,offsets,ring=get_surface_umbilics(mesh,k,d1,d2,patch_size=1.)
    assert ids.shape==kind.shape==(0,)
    assert xyz.shape==(0,3) and offsets.tolist()==[0] and ring.shape==(0,2)
    with pytest.raises(ValueError):
        get_surface_umbilics(mesh,k,d1,d2,patch_size=.5)


def test_single_open_triangle_has_no_eligible_umbilic_patch():
    mesh,k,d1,d2=disk(1.)
    indices=[0,1,2]
    triangle=(mesh[0][indices], [[0,1,2]])
    ids,*_=get_surface_umbilics(triangle,k[indices],d1[indices],d2[indices])
    assert len(ids)==0
