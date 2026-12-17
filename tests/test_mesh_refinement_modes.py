"""共细化、非流形布尔点面输出、等值细化和不舍入切分。"""
import numpy as np
import pytest
from compas.geometry import Box

from sindre_cgal.booleans import boolean_mesh_mesh_soup, corefine_mesh_constraints
from sindre_cgal.mesh_clipping import refine_mesh_isovalue
from sindre_cgal.repair import autorefine, has_self_intersections


A=np.array([[-2.,-2.,0.],[2.,-2.,0.],[0.,2.,0.]])
B=np.array([[0.,-1.,-1.],[0.,1.,-1.],[0.,0.,1.]])
F=np.array([[0,1,2]],dtype=np.int32)


def test_corefine_one_operand_and_mark_intersection():
    left,right=corefine_mesh_constraints((A,F),(B,F),refine="first",first_edges=[[0,1]])
    v,f,e=left
    assert len(f)>len(F)
    np.testing.assert_array_equal(right[0],B)
    np.testing.assert_array_equal(right[1],F)
    edge_rows=v[e]
    assert np.any(np.all(edge_rows[:,:,1]==-2,axis=1))
    assert np.any(np.all(edge_rows[:,:,0]==0,axis=1))
    _,only_right=corefine_mesh_constraints((A,F),(B,F),refine="second")
    assert len(only_right[1])>len(F)
    with pytest.raises(ValueError,match="Constraint"):
        corefine_mesh_constraints((A,F),(B,F),first_edges=[[1,1]])


def test_corefine_propagates_a_constraint_to_both_children_of_a_cut_edge():
    cutter = np.array([[.5, -6., -2.], [.5, 6., -2.], [.5, 0., 2.]])
    (v, f, edges), right = corefine_mesh_constraints(
        (A, F), (cutter, F), refine="first", first_edges=[[1, 0]],
    )
    marks = v[edges]
    children = marks[np.all(marks[:, :, 1] == -2., axis=1)]
    np.testing.assert_array_equal(sorted(map(tuple, np.sort(children[:, :, 0], axis=1))),
                                  [[-2., .5], [.5, 2.]])
    valid_edges = {tuple(sorted(pair)) for row in f for pair in zip(row, np.roll(row, -1))}
    assert {tuple(sorted(pair)) for pair in edges} <= valid_edges
    cut = marks[np.all(marks[:, :, 0] == .5, axis=1)]
    np.testing.assert_array_equal(np.sort(cut[:, :, 1], axis=None), [-2., 1.])
    np.testing.assert_array_equal(right[0], cutter)
    np.testing.assert_array_equal(right[1], F)


def test_native_soup_distinguishes_unrequested_empty_and_nonmanifold():
    v,f=Box.from_width_height_depth(2,2,2).to_vertices_and_faces(triangulated=True)
    v,f=np.asarray(v),np.asarray(f,dtype=np.int32)
    result=boolean_mesh_mesh_soup((v,f),(v+[2,2,0],f),operations=("union","intersection"))
    assert set(result)=={"union","intersection"}
    joined=result["union"]
    assert not joined["manifold"] and len(joined["faces"])>0
    overlap=result["intersection"]
    assert overlap["manifold"] and overlap["vertices"].shape==overlap["faces"].shape==(0,3)


def test_refine_scalar_field_inserts_points_and_marks_exact_level():
    v,f,values,edges=refine_mesh_isovalue((A,F),A[:,0],.25)
    assert len(v)>3 and len(f)>1 and len(edges)==1
    np.testing.assert_array_equal(values[edges],.25)
    np.testing.assert_allclose(v[edges,0],.25)
    np.testing.assert_array_equal(v[:3],A)
    with pytest.raises(ValueError,match="scalar"):
        refine_mesh_isovalue((A,F),[1.,2.],0.)


def test_raw_autorefinement_preserves_input_without_snap_grid():
    vertices=np.vstack((A,B))
    triangles=np.vstack((F,F+3))
    v,f=autorefine(vertices,triangles,snap=False)
    np.testing.assert_array_equal(v[:len(vertices)],vertices)
    assert len(f)>2
    assert not has_self_intersections(v,f)
