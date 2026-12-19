"""CGAL 点处理选项：索引、方向和几何尺度合同。"""
import numpy as np
import pytest

from sindre_cgal.reconstruction import (
    get_pointset_clusters,
    get_pointset_random_indices,
    get_pointset_vcm,
    get_pointset_vcm_feature_edges,
    orient_pointset_normals_mst,
    orient_pointset_normals_scanline,
    pointset_normal_estimation,
    pointset_outlier_removal,
    pointset_reduction,
    pointset_smoothing,
    structure_pointset_planes,
)


def planar_grid():
    x, y = np.meshgrid(np.linspace(-1, 1, 8), np.linspace(-1, 1, 8))
    return np.column_stack((x.ravel(), y.ravel(), np.zeros(x.size)))


def test_grid_point_records_and_minimum_cell_population():
    p = np.array([[.1, .1, .1], [.2, .3, .4], [2, 0, 0], [3.1, 4, 0], [3.1, 4, 0]])
    full = pointset_reduction(p, 1, return_indices=True)
    assert full.shape == (3,) and full.dtype == np.int32
    assert set(np.floor(p[full, 0])) == {0, 2, 3}
    selected = pointset_reduction(p, 1, min_points_per_cell=2, return_indices=True)
    assert set(np.floor(p[selected, 0])) == {0, 3}
    assert {tuple(r) for r in pointset_reduction(p, 1, min_points_per_cell=2)} <= {tuple(r) for r in p}
    with pytest.raises((ValueError, TypeError)):
        pointset_reduction(p, 1, min_points_per_cell=0)
    with pytest.raises(ValueError):
        pointset_reduction(p, 0, return_indices=True)


@pytest.mark.parametrize("removed,count", [(0., 12), (25., 9), (100., 0)])
def test_native_random_subset_preserves_original_index_type(removed, count):
    points = np.tile([1., 2., 3.], (12, 1))
    before = points.copy()
    ids = get_pointset_random_indices(points, removed_percentage=removed)
    assert ids.shape == (count,) and ids.dtype == np.int32
    assert len(np.unique(ids)) == count and np.all(np.diff(ids) > 0)
    assert np.all((0 <= ids) & (ids < len(points)))
    np.testing.assert_array_equal(points,before)


def test_connected_radius_and_separate_adjacency():
    points = np.column_stack(([0, .1, .41, .5, 1.5, 1.6], np.zeros((6, 2))))
    labels, links = get_pointset_clusters(points, neighbor_radius=.15, return_adjacencies=True, attraction_factor=2.2)
    assert labels.tolist() == [0, 0, 1, 1, 2, 2]
    assert links.tolist() == [[0, 1]]
    np.testing.assert_array_equal(labels, get_pointset_clusters(points, neighbor_radius=.15))
    np.testing.assert_array_equal(get_pointset_clusters(np.zeros((3, 3))), [0, 0, 0])
    assert get_pointset_clusters(np.empty((0, 3)),return_adjacencies=True)[1].shape == (0,2)


def test_outlier_radius_uses_native_fallback_for_isolated_points():
    p = np.concatenate((planar_grid(), [[15, 12, 17]]))
    result = pointset_outlier_removal(p, 8, 1.8, neighbor_radius=.6)
    assert len(result) >= len(p) // 2
    assert not np.any(np.all(result == p[-1], axis=1))
    with pytest.raises(ValueError):
        pointset_outlier_removal(p, 8, 1.8, neighbor_radius=np.inf)


def test_vcm_k_matches_explicit_summed_moments():
    rng = np.random.default_rng(901)
    x = rng.normal(size=(48,3))
    x /= np.linalg.norm(x,axis=1)[:,None]
    moments = get_pointset_vcm(x, offset_radius=.35)
    blended = get_pointset_vcm(x, offset_radius=.35, convolution_k=4)
    assert moments.shape == blended.shape == (len(x),6)
    dist = np.sum((x[:,None]-x[None,:])**2,axis=-1)
    neighbor_ids = np.argsort(dist,axis=1)[:,:4]
    np.testing.assert_allclose(blended,moments[neighbor_ids].sum(axis=1),rtol=1e-11,atol=1e-13)
    p,n = pointset_normal_estimation(x,method="vcm",offset_radius=.35,convolution_k=4)
    assert p.shape == n.shape == x.shape
    np.testing.assert_allclose(np.linalg.norm(n,axis=1),1,atol=1e-12)


def test_native_vcm_feature_spectrum_contract():
    # One well-defined plane (rank 1), one sharp ridge (two equal eigenvalues),
    # then the degenerate zero tensor that is not a feature.
    moments = [[0,0,0,0,0,1], [0,0,0,1,0,1], [0,0,0,0,0,0]]
    masks = get_pointset_vcm_feature_edges(moments,threshold=.24)
    assert masks.dtype == bool and masks.tolist() == [False,True,False]


@pytest.mark.parametrize("seed,use_radius", [(None,False),([0],False),([0],True)])
def test_independent_mst_preserves_rows_and_seed_direction(seed,use_radius):
    p = planar_grid()
    normals = np.tile([0.,0.,2.],(len(p),1))
    normals[::2] *= -1
    n,oriented = orient_pointset_normals_mst(p,normals,neighbors=8,
        seed_indices=seed,neighbor_radius=.46 if use_radius else None)
    assert oriented.all()
    np.testing.assert_allclose(n[:,:2],0)
    np.testing.assert_allclose(n[:,2],n[0,2])
    if seed is not None:
        np.testing.assert_allclose(n[0],[0,0,-1])


@pytest.mark.parametrize("mode", ["fallback","ids","angles","both"])
def test_scanline_preflight_and_scan_order(mode):
    x = np.linspace(-1,1,96)
    p = np.vstack((np.column_stack((x, np.zeros_like(x), .02*np.sin(x))),
                   np.column_stack((x[::-1], np.full_like(x, .05), .02*np.sin(x[::-1])))))
    n = np.tile([0.,0.,-7.],(len(p),1))
    indices = np.repeat([0,1],len(x)) if mode in ("ids","both") else None
    angles = np.degrees(np.arctan2(p[:,0],3-p[:,2])) if mode in ("angles","both") else None
    fitted = orient_pointset_normals_scanline(p,n,scanline_ids=indices,scan_angles=angles)
    assert fitted.shape == p.shape
    np.testing.assert_allclose(np.linalg.norm(fitted,axis=1),1)
    if angles is None:
        assert np.all(fitted[:,2] > 0)
    with pytest.raises(ValueError):
        orient_pointset_normals_scanline(np.zeros((5,3)),n[:5])


def test_structure_uses_supplied_plane_and_budget():
    p = planar_grid()
    p[:,2] = .03*np.sin(p[:,0])
    normals = np.tile([0.,0.,1.],(len(p),1))
    eps=.19
    points, output_normals = structure_pointset_planes(
        p,normals,[[0,0,6,0]],np.zeros(len(p),int),epsilon=eps
    )
    assert points.shape == output_normals.shape and len(points)>0
    np.testing.assert_allclose(points[:,2],0,atol=1e-12)
    with pytest.raises(OverflowError,match="budget"):
        structure_pointset_planes(p,normals,[[0,0,1,0]],np.zeros(len(p),int),epsilon=1e-10)


@pytest.mark.parametrize("method", ["pca","jet"])
def test_explicit_normal_radius_fits_tangent_plane(method):
    p = planar_grid()
    points,normals = pointset_normal_estimation(p,method=method,neighbors=12,neighbor_radius=.65)
    assert points.shape == normals.shape == p.shape
    np.testing.assert_allclose(np.abs(normals[:,2]),1,atol=1e-10)


def test_jet_smoothing_degree_and_radius_preserve_exact_plane():
    p = planar_grid()
    result = pointset_smoothing(p,neighbors=10,neighbor_radius=.72,degree_fitting=1,degree_monge=1)
    np.testing.assert_allclose(result,p,atol=1e-10)
    with pytest.raises(ValueError):
        pointset_smoothing(p,neighbors=10,degree_fitting=1,degree_monge=2)


@pytest.mark.parametrize(("radius", "neighbors"), [(.72, 10), (.03, 3)])
def test_jet_radius_keeps_the_fitted_query_for_tilted_plane_and_sparse_fallback(radius, neighbors):
    p = planar_grid()
    p[:, 2] = .25 * p[:, 0] - .5 * p[:, 1] + 7.
    p = p[np.random.default_rng(42).permutation(len(p))]
    before = p.copy()
    result = pointset_smoothing(
        p, neighbors=neighbors, iterations=2, neighbor_radius=radius, degree_fitting=1, degree_monge=1,
    )
    np.testing.assert_allclose(result, before, rtol=0., atol=1e-10)
    np.testing.assert_array_equal(p, before)


@pytest.mark.parametrize("kwargs",[
    {"offset_radius":0.}, {"offset_radius":.5,"convolution_k":999},
    {"offset_radius":.5,"convolution_radius":.2,"convolution_k":3},
])
def test_vcm_covariance_guards(kwargs):
    with pytest.raises(ValueError):
        get_pointset_vcm(planar_grid(),**kwargs)
