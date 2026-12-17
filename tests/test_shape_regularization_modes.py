"""CGAL 主方向、二维角度/偏移规整及原始索引合同。"""
import numpy as np
import pytest

from sindre_cgal.shape_regularization import (
    get_contour_direction_count,
    get_segment_groups_2d,
    get_segment_neighbors_2d,
    get_unique_segments_2d,
    orient_contour_edge,
    regularize_contour_2d,
    regularize_segments_2d,
)


def test_custom_directions_count_and_single_edge():
    p=np.array([[0.,0.],[4.,.2],[4.1,2.2],[.1,2.]])
    custom=[[1.,0.]]
    out=regularize_contour_2d(p,max_offset=.05,directions=custom)
    edge=orient_contour_edge(p,0,directions=custom)
    assert out.shape==(4,2)
    assert edge.shape==(2,2)
    assert abs(edge[1,1]-edge[0,1])<1e-12
    np.testing.assert_allclose(edge.mean(0),p[:2].mean(0),atol=1e-12)
    assert get_contour_direction_count(p,directions=custom)==1
    assert get_contour_direction_count(p,method="longest")==1


@pytest.mark.parametrize("adjust", [True,False])
def test_multiple_strategy_adjustment_is_explicit(adjust):
    p=np.array([[0.,0.],[3.,.03],[3.04,2.],[.05,2.02]])
    assert get_contour_direction_count(p,adjust_directions=adjust)>=1
    assert len(regularize_contour_2d(p,max_offset=.1,adjust_directions=adjust))>=3
    with pytest.raises(ValueError):
        orient_contour_edge(p,4,adjust_directions=adjust)
    with pytest.raises(ValueError):
        get_contour_direction_count(p,directions=[[0.,0.]])


def test_angle_qp_improves_parallel_agreement_with_length_preservation():
    p=np.array([[[0.,0.],[2.,.08]],[[.1,1.],[2.1,.88]]])
    before=p.copy()
    q=regularize_segments_2d(p,mode="angle",max_change=8.)

    def direction(s):
        return np.arctan2(s[:, 1, 1] - s[:, 0, 1], s[:, 1, 0] - s[:, 0, 0])

    assert abs(np.diff(direction(q))[0]) < abs(np.diff(direction(p))[0])
    np.testing.assert_allclose(np.linalg.norm(q[:,1]-q[:,0],axis=1),np.linalg.norm(p[:,1]-p[:,0],axis=1))
    np.testing.assert_array_equal(p,before)


def test_grouped_offset_qp_keeps_omitted_segment_fixed():
    p=np.array([[[0.,0.],[1.,0.]],[[1.,.06],[2.,.06]],[[3.,.2],[4.,.2]]])
    q=regularize_segments_2d(p,mode="offset",max_change=.2,groups=[[0,1]])
    assert abs(q[0,0,1]-q[1,0,1])<.06
    np.testing.assert_array_equal(q[2],p[2])
    np.testing.assert_allclose(q[:,:,0],p[:,:,0],atol=1e-12)
    with pytest.raises(ValueError):
        regularize_segments_2d(p,mode="offset",max_change=.2,groups=[[0,1],[1,2]])


def test_parallel_collinear_orthogonal_and_preserve_order():
    p=np.array([[[0.,0.],[1.,0.]],[[3.,0.],[3.,1.]],[[1.,.02],[2.,.02]],[[1.,3.],[2.,3.]]])

    def convert(groups):
        return {frozenset(row) for row in groups}

    assert convert(get_segment_groups_2d(p,relation="parallel"))=={frozenset([0,2,3]),frozenset([1])}
    assert convert(get_segment_groups_2d(p,relation="collinear",max_offset=.1))=={
        frozenset([0,2]),frozenset([1]),frozenset([3])}
    assert convert(get_segment_groups_2d(p,relation="orthogonal"))=={frozenset([0,1,2,3])}
    assert convert(get_segment_groups_2d(p,relation="parallel",preserve_order=True))=={
        frozenset([0]),frozenset([1]),frozenset([2,3])}
    unique=get_unique_segments_2d(p,max_offset=.1)
    assert unique.shape==(3,2,2)
    assert np.any(np.ptp(unique[:,:,0],axis=1)>1.5)


def test_delaunay_midpoint_neighbors_and_groups():
    p=np.array([[[0.,0.],[1.,0.]],[[1.,1.],[2.,1.]],[[3.,1.],[4.,1.]],[[3.,0.],[4.,0.]]])
    adjacency=get_segment_neighbors_2d(p)
    assert len(adjacency)==4
    for i,neighbors in enumerate(adjacency):
        assert len(neighbors)>=2 and i not in neighbors
        assert all(i in adjacency[j] for j in neighbors)
    grouped=get_segment_neighbors_2d(p,groups=[[0,1],[2,3]])
    assert [a.tolist() for a in grouped]==[[1],[0],[3],[2]]
    with pytest.raises(ValueError):
        get_segment_neighbors_2d(np.array([p[0],p[0][::-1]]))
