import numpy as np
import pytest

from sindre_cgal.geometry_primitives import (
    fit_geometry_line, fit_geometry_plane, get_geometry_barycenter, get_geometry_centroid,
)
from sindre_cgal.geometry_weights import get_distance_weights, get_three_point_weights, get_triangle_region_areas


def test_native_length_and_area_centroids_and_fits():
    segments=np.array([[[0.,0.,0.],[4.,0.,0.]],[[0.,1.,0.],[2.,1.,0.]]])
    np.testing.assert_allclose(get_geometry_centroid(segments,kind="segments"),[5/3,1/3,0.])
    np.testing.assert_allclose(get_geometry_centroid(segments,kind="segments",measure=0),[1.5,.5,0.])
    center,direction,score=fit_geometry_line(np.array([[[-2.,0.,0.],[2.,0.,0.]],
                                                       [[0.,-1.,0.],[0.,1.,0.]]]),kind="segments")
    np.testing.assert_allclose(center,0.)
    np.testing.assert_allclose(np.abs(direction),[1,0,0])
    assert score>.5
    triangles=np.array([[[0.,0.,2.],[4.,0.,2.],[0.,4.,2.]],[[0.,0.,2.],[0.,1.,2.],[-1.,0.,2.]]])
    center,n,quality=fit_geometry_plane(triangles,kind="triangles")
    np.testing.assert_allclose(center,get_geometry_centroid(triangles,kind="triangles"))
    np.testing.assert_allclose(np.abs(n),[0,0,1])
    assert quality==pytest.approx(1.)
    with pytest.raises(ValueError,match="Measure|measure"):
        fit_geometry_line(segments,kind="segments",measure=2)


def test_centroid_integrates_each_tetrahedron_boundary_measure():
    tet = np.array([[0., 0., 0.], [2., 0., 0.], [0., 3., 0.], [0., 0., 4.]])
    np.testing.assert_allclose(get_geometry_centroid(tet[None], kind="tetrahedra", measure=0), tet.mean(axis=0))
    np.testing.assert_allclose(get_geometry_centroid(tet[None], kind="tetrahedra", measure=3), tet.mean(axis=0))
    edges = tet[[[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]]
    lengths = np.linalg.norm(edges[:, 1] - edges[:, 0], axis=1)
    edge_centroid = np.average(edges.mean(axis=1), weights=lengths, axis=0)
    np.testing.assert_allclose(get_geometry_centroid(tet[None], kind="tetrahedra", measure=1), edge_centroid)
    faces = tet[[[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]]
    areas = np.linalg.norm(np.cross(faces[:, 1] - faces[:, 0], faces[:, 2] - faces[:, 0]), axis=1) / 2
    area_centroid = np.average(faces.mean(axis=1), weights=areas, axis=0)
    np.testing.assert_allclose(get_geometry_centroid(tet[None], kind="tetrahedra", measure=2), area_centroid)
    tri_edges = tet[[[0, 1], [1, 2], [2, 0]]]
    tri_lengths = np.linalg.norm(tri_edges[:, 1] - tri_edges[:, 0], axis=1)
    tri_centroid = np.average(tri_edges.mean(axis=1), weights=tri_lengths, axis=0)
    np.testing.assert_allclose(get_geometry_centroid(faces[:1], kind="triangles", measure=1), tri_centroid)


def test_barycenter_is_native_normalized_weighted_point():
    result=get_geometry_barycenter([[4.,0.,1.],[0.,8.,1.]],[3.,1.])
    np.testing.assert_allclose(result,[3.,2.,1.])
    with pytest.raises(ValueError,match="weight"):
        get_geometry_barycenter([[4.,0.,1.],[0.,8.,1.]],[1.,-1.])


@pytest.mark.parametrize("dim",[2,3])
def test_ordinary_voronoi_areas_and_distance_weights(dim):
    t=np.array([[0.,0.,0.],[2.,0.,0.],[0.,2.,0.]])[:,:dim]
    out=get_triangle_region_areas(t[None], method="voronoi")
    np.testing.assert_allclose(out,[[1.,.5,.5]])
    sites=np.array([[3.,4.,0.],[0.,2.,0.]])[:,:dim]
    q=np.zeros(dim)
    np.testing.assert_allclose(get_distance_weights(sites,q),[1/5,1/2])
    np.testing.assert_allclose(get_distance_weights(sites,q,method="shepard",power=2.),[1/25,1/4])


def test_ordered_three_point_family_rejects_singular_areas():
    p=np.array([[1.,0.],[0.,1.],[-1.,0.],[.1,-.1]])
    w=get_three_point_weights(p[None],power=1.)
    assert w.shape==(1,) and np.isfinite(w).all()
    p[3]=[.5,.5]
    with pytest.raises(ValueError,match="Degenerate"):
        get_three_point_weights(p[None],power=1.)
