"""原生裁剪模式的整包回归：面积、体积、方向、接缝和输出拓扑。"""
import numpy as np
import pytest

from sindre_cgal.mesh_clipping import (
    clip_mesh_box, clip_mesh_cutter, clip_mesh_plane, split_mesh_box, split_mesh_cutter,
    split_mesh_plane,
)


def cube(lo=0., hi=1.):
    vertices=np.array([
        [lo,lo,lo],[hi,lo,lo],[hi,hi,lo],[lo,hi,lo],
        [lo,lo,hi],[hi,lo,hi],[hi,hi,hi],[lo,hi,hi],
    ])
    faces=np.array([
        [0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],
        [1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7],
    ],dtype=np.int32)
    return vertices,faces


def volume(vf):
    v,f=vf
    a,b,c=np.moveaxis(v[f],1,0)
    return np.einsum("ij,ij->i",a,np.cross(b,c)).sum()/6


def area(vf):
    v,f=vf
    a,b,c=np.moveaxis(v[f],1,0)
    return np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2


def test_box_surface_volume_and_no_coplanar_mode():
    vf=cube()
    bbox=([-.1,-.1,-.1],[.5,1.1,1.1])
    assert area(clip_mesh_box(vf,bbox)) == pytest.approx(3.)
    assert volume(clip_mesh_box(vf,bbox,cap=True)) == pytest.approx(.5)
    contact=([0.,0.,0.],[1.,1.,1.])
    v, f = clip_mesh_box(vf, contact)
    np.testing.assert_array_equal(v, vf[0])
    assert {tuple(sorted(row)) for row in f} == {tuple(sorted(row)) for row in vf[1]}
    assert volume((v, f)) == pytest.approx(1.)
    assert volume(clip_mesh_box(vf, contact, cap=True)) == pytest.approx(1.)
    assert len(clip_mesh_box(vf,contact,keep_coplanar=False)[1])==0


def test_noncompact_box_preserves_faces_that_only_touch_along_an_edge():
    p = np.array([[0., .125, .125], [0., .625, .125], [.125, .125, .625]])
    source = (p, np.asarray([[0, 1, 2]], dtype=np.int32))
    bounds = ([0, 0, 0], [1, 1, 1])
    clipped = clip_mesh_box(source, bounds, keep_coplanar=False)
    assert len(clipped[1]) == 1
    assert area(clipped) == pytest.approx(area(source))
    p[:, 0] = 0
    assert len(clip_mesh_box(source, bounds)[1]) == 1
    assert len(clip_mesh_box(source, bounds, keep_coplanar=False)[1]) == 0


def test_capped_box_preserves_the_unbounded_side_of_an_inward_shell():
    v, faces = cube(.25, .75)
    bounds = ([0, 0, 0], [1, 1, 1])
    inner = clip_mesh_box((v, faces), bounds, cap=True)
    assert volume(inner) == pytest.approx(.125)
    outer = clip_mesh_box((v, faces[:, ::-1]), bounds, cap=True)
    # 向内壳的有界分量不入选：结果为单位外盒减去 .5 边长的空腔。
    assert volume(outer) == pytest.approx(.875)
    assert area(outer) == pytest.approx(7.5)
    _, f = outer
    edge_rows = np.sort(np.concatenate((f[:, [0, 1]], f[:, [1, 2]], f[:, [0, 2]])), axis=1)
    _, adjacent = np.unique(edge_rows, axis=0, return_counts=True)
    assert np.all(adjacent == 2)


def test_clip_mesh_surface_and_volume_preserve_cutter_orientation():
    c=cube(.25,1.25)
    vf=cube()
    saved=[x.copy() for x in c]
    assert volume(clip_mesh_cutter(vf,c,cap=True))==pytest.approx(.75**3)
    assert area(clip_mesh_cutter(vf,c))==pytest.approx(3*.75**2)
    assert area(clip_mesh_cutter(vf,c,read_only_cutter=True))==pytest.approx(3*.75**2)
    complement=c[0],c[1][:,::-1]
    assert area(clip_mesh_cutter(vf,complement))==pytest.approx(6.-3*.75**2)
    for x,y in zip(c,saved):
        np.testing.assert_array_equal(x,y)


def test_cut_noncompact_and_read_only_control_conflicts():
    vf=cube()
    assert not len(clip_mesh_cutter(vf,vf,keep_coplanar=False)[1])
    with pytest.raises(ValueError,match="Incompatible"):
        clip_mesh_cutter(vf,vf,read_only_cutter=True,cap=True)
    with pytest.raises(ValueError,match="closed"):
        clip_mesh_cutter((vf[0],vf[1][:-1]),cube(.25,1.25),cap=True)


@pytest.mark.parametrize("cutter",["plane","box","mesh"])
def test_split_retains_area_and_duplicates_seam(cutter):
    vf=cube()
    if cutter=="plane":
        v,f=split_mesh_plane(vf,[1.,0.,0.,-.5])
        chosen=v[v[:,0]==.5]
    elif cutter=="box":
        v,f=split_mesh_box(vf,([-.1,-.1,-.1],[.5,1.1,1.1]))
        chosen=v[v[:,0]==.5]
    else:
        v,f=split_mesh_cutter(vf,cube(.25,1.25),read_only_cutter=True)
        chosen=v
    assert area((v,f))==pytest.approx(6.)
    assert len(chosen)>len(np.unique(chosen,axis=0))
    assert not np.array_equal(f,vf[1])


def test_clip_convex_supporting_planes_and_polygon_output():
    vf=cube()
    assert volume(clip_mesh_plane(vf,[1.,0.,0.,-.5],cap=True,convex=True))==pytest.approx(.5)
    with pytest.raises(ValueError,match="closed"):
        clip_mesh_plane((vf[0],vf[1][:-1]),[1.,0.,0.,-.5],cap=True,convex=True)
    pts=np.array([[-1.,0.,0.],[-1.,1.,0.],[1.,0.,0.]])
    v,offsets,indices=clip_mesh_plane(
        (pts,np.array([[0,1,2]])),[1.,0.,0.,0.],polygonal=True,
    )
    np.testing.assert_array_equal(offsets,[0,4])
    assert len(np.unique(indices))==4
    assert np.all(v[indices,0]<=0.)


def test_self_crossing_surface_allowed_only_explicitly():
    pts=np.array([[-1.,-1.,0.],[1.,-1.,0.],[0.,1.,0.],
                   [-1.,0.,-1.],[1.,0.,-1.],[0.,0.,1.]])
    f=np.array([[0,1,2],[3,4,5]])
    with pytest.raises(ValueError,match="Self-intersection"):
        clip_mesh_plane((pts,f),[1.,0.,0.,0.],polygonal=True)
    v,offsets,ids=clip_mesh_plane(
        (pts,f),[1.,0.,0.,0.],allow_self_intersections=True,polygonal=True,
    )
    assert np.all(v[ids,0]<=0.) and len(offsets)==3
    with pytest.raises(ValueError,match="Incompatible"):
        clip_mesh_plane((pts,f),[1.,0.,0.,0.],cap=True,allow_self_intersections=True)


def test_reject_invalid_box_and_nonfinite_or_degenerate_planes():
    vf=cube()
    with pytest.raises(ValueError,match="strictly ordered"):
        clip_mesh_box(vf,([.5,0,0],[.5,1,1]))
    for plane in ([0,0,0,1],[1.,np.nan,0.,0.]):
        with pytest.raises(ValueError,match="nonzero normal"):
            clip_mesh_plane(vf,plane,polygonal=True)
