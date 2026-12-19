"""三维 Nef 集合：开闭边界、低维集合、无界区域及精确查询。"""
from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.spatial_nef import SpatialNefSet


def hs(a,b,c,d=0,closed=True):
    return SpatialNefSet.from_halfspace([a,b,c,d],closed=closed)


def cube(closed=True):
    answer=SpatialNefSet.complete()
    for a,b,c in ([1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]):
        answer=answer & hs(a,b,c,1,closed=closed)
    return answer


def test_axis_aligned_halfspace_open_and_closed_exact_binary_threshold():
    xx=np.array([np.nextafter(.1,-np.inf),.1,np.nextafter(.1,np.inf),-3e20,3e20])
    pts=np.column_stack([xx,np.ones(5),np.zeros(5)])
    closed,dimensions=hs(1,0,0,-.1).locate(pts)
    opened,other_dim=hs(1,0,0,-.1,closed=False).locate(pts)
    np.testing.assert_array_equal(closed,[False,True,True,False,True])
    np.testing.assert_array_equal(opened,[False,False,True,False,True])
    np.testing.assert_array_equal(dimensions,[3,2,3,3,3])
    np.testing.assert_array_equal(other_dim,dimensions)


def test_oblique_homogeneous_and_exact_rational_coefficients():
    coeff=np.array([.3,-.625,7.125,-.1])
    points=np.random.default_rng(11).uniform(-3,3,(50,3))
    expected=[sum(Fraction(a)*Fraction(b) for a,b in zip(coeff,[*p,1]))>0 for p in points]
    out=SpatialNefSet.from_halfspace(coeff,closed=False).contains(points)
    np.testing.assert_array_equal(out,expected)


def test_cube_exterior_volume_face_edge_vertex_dimensions():
    pts=[[0.,0.,0.],[1.,0.,0.],[1.,1.,0.],[1.,1.,1.],[2.,1.,1.]]
    a,d=cube().locate(pts)
    np.testing.assert_array_equal(a,[True,True,True,True,False])
    np.testing.assert_array_equal(d,[3,2,1,0,3])
    np.testing.assert_array_equal(cube(False).contains(pts),[True,False,False,False,False])


def test_defining_pure_faces_edges_and_points():
    xy=hs(0,0,1)&hs(0,0,-1)
    x=xy&hs(0,1,0)&hs(0,-1,0)
    origin=x&hs(1,0,0)&hs(-1,0,0)
    query=[[0,0,0],[2,0,0],[0,2,0],[0,0,2]]
    np.testing.assert_array_equal(xy.contains(query),[True,True,True,False])
    np.testing.assert_array_equal(x.contains(query),[True,True,False,False])
    np.testing.assert_array_equal(origin.contains(query),[True,False,False,False])
    np.testing.assert_array_equal(origin.locate(query)[1],[0,3,3,3])
    np.testing.assert_array_equal(x.regularization().contains(query),[False]*4)
    np.testing.assert_array_equal(x.boundary().contains(query),x.contains(query))


def test_boolean_set_difference_neither_regularizes_nor_mutates():
    a=hs(1,0,0)
    b=hs(0,1,0,closed=False)
    pts=[[0,0,4],[1,-1,0],[1,1,0],[-1,-1,-1],[-1,1,0]]
    av=np.array([True,True,True,False,False])
    bv=np.array([False,False,True,False,True])
    for op,expected in [(a&b,av&bv),(a|b,av|bv),(a-b,av&~bv),(a^b,av^bv),(~a,~av)]:
        np.testing.assert_array_equal(op.contains(pts),expected)
    np.testing.assert_array_equal(a.contains(pts),av)
    np.testing.assert_array_equal(b.contains(pts),bv)


def test_open_boundary_closure_and_interior():
    n=hs(1,0,0,closed=False)
    query=[[0,0,0],[1,0,0],[-1,0,0]]
    np.testing.assert_array_equal(n.boundary().contains(query),[True,False,False])
    np.testing.assert_array_equal(n.closure().contains(query),[True,True,False])
    np.testing.assert_array_equal(n.closure().interior().contains(query),[False,True,False])
    np.testing.assert_array_equal(n.regularization().contains(query),[True,True,False])


def test_empty_complete_and_zero_query_rows():
    points=[[0,0,0],[-2,3,4]]
    np.testing.assert_array_equal(SpatialNefSet.complete().contains(points),[True,True])
    np.testing.assert_array_equal(SpatialNefSet.empty().contains(points),[False,False])
    m,d=SpatialNefSet.empty().locate(np.empty((0,3)))
    assert m.dtype==bool and d.dtype==np.int32 and m.shape==d.shape==(0,)


@pytest.mark.parametrize("coeff,msg", [
    ([0,0,0,5],"nonzero"),
    ([1,np.inf,0,1],"finite"),
    ([1,0,0,np.nan],"finite"),
    ([1,0,0],"coefficients"),
])
def test_invalid_halfspace(coeff,msg):
    with pytest.raises(ValueError,match=msg):
        SpatialNefSet.from_halfspace(coeff)


@pytest.mark.parametrize("points,msg", [
    ([[1,2]],"query points"), ([[1,2,np.nan]],"finite"),
    ([[1,2,np.inf]],"finite"),
])
def test_invalid_query(points,msg):
    with pytest.raises(ValueError,match=msg):
        hs(1,0,0).contains(points)


def _tetra_surface():
    return np.vstack((np.zeros((1, 3)), np.eye(3))), np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])


def test_nef_native_mesh_constructor_and_simple_polyhedron_export():
    v, f = _tetra_surface()
    nef = SpatialNefSet.from_mesh((v, f))
    assert nef.is_valid() and nef.is_simple() and not nef.is_empty() and not nef.is_space()
    marked, dims = nef.locate([[.2, .2, .2], [0, 0, 0], [1, 1, 1]])
    np.testing.assert_array_equal(marked, [True, True, False])
    np.testing.assert_array_equal(dims, [3, 0, 3])
    nv, nf = nef.to_mesh()
    assert len(nv) == len(nf) == 4
    assert set(map(tuple, nv)) == set(map(tuple, v))
    assert all(len(ring) == 3 for ring in nf)


def test_nef_polygon_construction_and_general_mesh_formats():
    v = [[0, 0, 1], [2, 0, 1], [2, 1, 1], [1, 1, 1], [1, 2, 1], [0, 2, 1]]
    obj = SpatialNefSet.from_polygon(v)
    assert obj.is_valid() and not obj.is_empty()
    np.testing.assert_array_equal(obj.contains([[.25, 1.5, 1], [1.5, 1.5, 1], [.5, .5, 2]]), [True, False, False])
    with pytest.raises(ValueError, match="closed, simple"):
        obj.to_mesh()
    nv, faces = obj.to_polygon_mesh(triangulate=True)
    assert nv.shape[1] == faces.shape[1] == 3
    triangles = nv[faces]
    cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    assert np.linalg.norm(cross, axis=1).sum() / 2 == pytest.approx(3.)


@pytest.mark.parametrize("reverse", [False, True])
def test_nef_exact_oblique_concave_polygon_is_a_finite_bounded_sheet(reverse):
    # z=1+x+2y；XY 的左下角边界额外保留一个共线原始顶点。
    xy = np.array([[0, 0], [1, 0], [2, 0], [2, 1], [1, 1], [1, 2], [0, 2]], dtype=float)
    vertices = np.column_stack((xy, 1 + xy[:, 0] + 2 * xy[:, 1]))
    poly = SpatialNefSet.from_polygon(vertices[::-1] if reverse else vertices)
    inside_z = 4.5
    marks, dimensions = poly.locate([
        [0.5, 1.5, inside_z],
        [0.5, 1.5, np.nextafter(inside_z, np.inf)],
        [0.5, 1.5, np.nextafter(inside_z, -np.inf)],
        [1.5, 1.5, 5.5],
        [0.5, 2, 5.5],
        [0, 0, 1],
    ])
    np.testing.assert_array_equal(marks, [True, False, False, False, True, True])
    np.testing.assert_array_equal(dimensions, [2, 3, 3, 3, 1, 0])
    assert poly.is_valid() and poly.regularization().is_empty()
    nv, faces = poly.to_polygon_mesh(triangulate=True)
    np.testing.assert_array_equal(nv[:, 2], 1 + nv[:, 0] + 2 * nv[:, 1])
    t = nv[faces]
    area = np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1).sum() / 2
    assert area == pytest.approx(3 * np.sqrt(6))


def test_nef_polygon_still_rejects_nonplanar_and_self_crossing_rings():
    with pytest.raises(ValueError, match="exactly coplanar"):
        SpatialNefSet.from_polygon([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0.25]])
    with pytest.raises(ValueError, match="crosses"):
        SpatialNefSet.from_polygon([[0, 0, 0], [2, 2, 0], [2, 0, 0], [0, 2, 0]])


def test_open_nef_from_triangle_mesh_keeps_area_and_no_solid():
    v, f = _tetra_surface()
    obj = SpatialNefSet.from_mesh((v[:3], f[:1]), open_surface=True)
    np.testing.assert_array_equal(obj.contains([[.25, .25, 0], [.25, .25, .1]]), [True, False])
    nv, faces = obj.to_polygon_mesh(triangulate=False)
    assert len(nv) == 3 and len(faces) == 1
    with pytest.raises(ValueError, match="closed"):
        SpatialNefSet.from_mesh((v[:3], f[:1]))


def test_nef_exact_point_segment_and_polyline_native_constructors():
    points = SpatialNefSet.from_points([[0, 0, 0], [1, 0, 0], [0, 0, 0]])
    segment = SpatialNefSet.from_segment([0, 0, 0], [1, 0, 0])
    poly = SpatialNefSet.from_polylines([[[0, 0, 0], [1, 0, 0], [1, 1, 0]], [[2, 0, 0], [2, 1, 0]]])
    query = [[0, 0, 0], [.5, 0, 0], [1, .5, 0], [2, .5, 0]]
    np.testing.assert_array_equal(points.contains(query), [True, False, False, False])
    np.testing.assert_array_equal(segment.contains(query), [True, True, False, False])
    np.testing.assert_array_equal(poly.contains(query), [True, True, True, True])
    assert points < segment < poly
    assert poly >= segment and points == SpatialNefSet.from_points([[1, 0, 0], [0, 0, 0]])
    assert SpatialNefSet.from_points([]).is_empty()
    with pytest.raises(ValueError, match="exported as a polygon mesh"):
        segment.to_polygon_mesh()


@pytest.mark.parametrize("selection,expected", [
    ("closed", [False, True, True]), ("open", [False, False, True]), ("plane", [False, True, False]),
])
def test_ambient_spatial_nef_plane_selection_is_exact(selection, expected):
    n = cube()
    clipped = n.clip_plane([1., 0, 0, -.5], selection=selection)
    np.testing.assert_array_equal(clipped.contains([[.25, 0, 0], [.5, 0, 0], [.75, 0, 0]]), expected)
    assert clipped < n


def test_exact_affine_and_selection_keep_parent_unchanged():
    n = SpatialNefSet.from_segment([0., 0, 0], [1, 0, 0])
    moved = n.affine([[2, 0, 0, 3], [0, 1, 0, 2], [0, 0, 1, -1]])
    np.testing.assert_array_equal(moved.contains([[3, 2, -1], [4, 2, -1], [5, 2, -1], [0, 0, 0]]), [True, True, True, False])
    assert n.contains([[0, 0, 0]]).item()
    with pytest.raises(ValueError, match="nonsingular"):
        n.affine([[1., 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0]])


def test_local_sphere_map_keeps_its_original_temporary_nef_owner():
    import gc

    link = cube().get_vertex_sphere_map([1., 1, 1])
    gc.collect()
    directions = [[-1., -1, -1], [1, 0, 0], [-1, 0, 0]]
    included, dimension = link.locate(directions)
    np.testing.assert_array_equal(included, [True, False, True])
    assert dimension[0] == 2 and dimension[2] in (0, 1)
    with pytest.raises(ValueError, match="nonzero"):
        link.contains([[0, 0, 0]])
    with pytest.raises(ValueError, match="exact finite vertex"):
        cube().get_vertex_sphere_map([0.5, 0, 0])


def test_extended_nef_complement_is_not_exportable_as_bounded_mesh():
    v, f = _tetra_surface()
    a = SpatialNefSet.from_mesh((v, f))
    assert (a | ~a).is_space() and (a & ~a).is_empty()
    with pytest.raises(ValueError, match="bounded"):
        (~a).to_polygon_mesh()


@pytest.mark.parametrize("kind", ["crossing", "overlapping"])
def test_native_polyline_preconditions_are_enforced(kind):
    lines = ([[[0, 0, 0], [2, 2, 0]], [[0, 2, 0], [2, 0, 0]]] if kind == "crossing"
             else [[[0, 0, 0], [2, 0, 0], [1, 0, 0]]])
    with pytest.raises(ValueError, match="cross|folds back"):
        SpatialNefSet.from_polylines(lines)
