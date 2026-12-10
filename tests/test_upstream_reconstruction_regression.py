"""CGAL 6.2.1 官方示例等价回归：点集、重建与空间索引。

数据均为解析构造或固定种子的自生成数据。各测试引用官方示例源文件，
但独立验算实际 Python 绑定输出，不依赖上游 CLI 或新增测试数据许可。
"""

from collections import Counter

import numpy as np
import pytest


def _edge_incidence(faces):
    """统计索引面壳的无向边出现次数与带方向差。"""
    count, signed = Counter(), Counter()
    for face in faces:
        for i, j in zip(face, np.roll(face, -1)):
            k = (min(i,j), max(i,j))
            count[k] += 1
            signed[k] += 1 if i < j else -1
    return count, signed


def test_spatial_searching_batch_knn_farthest_and_exact_ranges():
    """Spatial_searching：nearest_neighbor_searching.cpp / Range_searching.cpp。"""
    from sindre_cgal.spatial import PointKDTree

    rng = np.random.default_rng(74019)
    points = rng.integers(-1024, 1024, size=(12288, 3)).astype(float)/32
    points[:4] = [[0, 0, 0], [1, 0, 0], [-1, 0, 0], [1, 0, 0]]
    queries = np.vstack([[0, 0, 0], rng.integers(-1024, 1024, size=(15, 3))/32])
    tree = PointKDTree(points)
    # 二进制有理坐标使所有距离比较和并列顺序均可直接逐行核验。
    squared = np.sum((queries[:,None,:]-points[None,:,:])**2, axis=-1)
    for farthest in (False, True):
        result, distances = tree.get_neighbors(queries, 17, farthest=farthest)
        expected = np.argsort(-squared if farthest else squared, axis=1, kind="stable")[:, :17]
        np.testing.assert_array_equal(result, expected)
        np.testing.assert_allclose(distances, np.take_along_axis(squared, expected, axis=1), rtol=1e-14, atol=0)
    np.testing.assert_array_equal(tree.get_points_in_radius([0,0,0], 1), np.flatnonzero(squared[0] <= 1))
    lo, hi = np.array([-1,-7,0]), np.array([1,13,5])
    np.testing.assert_array_equal(
        tree.get_points_in_box(lo, hi), np.flatnonzero(np.all((points>=lo)&(points<=hi), axis=1))
    )


def test_orthtree_leaf_assignments_match_geometric_traversal():
    """Orthtree：octree_build_with_custom_split.cpp / test_octree_locate.cpp。"""
    from sindre_cgal.point_orthtree import partition_points

    rng = np.random.default_rng(7622)
    points = rng.integers(-1024, 1024, (4096,3)).astype(float)/16
    bounds, parent, children, point_leaf = partition_points(points, max_depth=14, max_points=19)
    nodes = np.zeros(len(points), dtype=np.int32)
    for _ in range(15):
        active = (children[nodes,0] != -1)
        if not active.any():
            break
        old = nodes[active]
        midpoint = bounds[old].mean(axis=1)
        slot = ((points[active] >= midpoint) * [1,2,4]).sum(axis=1)
        nodes[active] = children[old,slot]
        np.testing.assert_array_equal(parent[nodes[active]], old)
    else:
        pytest.fail("Octree traversal did not reach a leaf within its depth bound")
    np.testing.assert_array_equal(nodes, point_leaf)
    assert np.max(np.bincount(nodes)) <= 19
    assert np.all(points >= bounds[nodes,0]) and np.all(points <= bounds[nodes,1])


def test_orthtree_all_coincident_points_terminate():
    """同坐标无法拆分时保持原行，不无限分裂。"""
    from sindre_cgal.point_orthtree import partition_points

    points = np.repeat([[2.,-1.,3.]], 3072, axis=0)
    bounds, parent, children, leaves = partition_points(points, max_depth=20, max_points=1)
    assert len(bounds) == 1 and parent.tolist() == [-1]
    np.testing.assert_array_equal(children, np.full((1,8), -1))
    np.testing.assert_array_equal(leaves, np.zeros(len(points), dtype=int))


def test_aabb_closed_mesh_classifier_and_nearest_on_known_cube():
    """AABB_tree/AABB_triangle_3_example.cpp 与 Polygon_mesh_processing/point_inside_example.cpp。"""
    from sindre_cgal.spatial import ClosedMeshClassifier, TriangleAABBTree

    v = np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]],float)
    f = np.array([[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],
                  [1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]],np.int32)
    rng = np.random.default_rng(7803)
    queries = np.vstack((rng.integers(-24,40,(1280,3))/16, *v))
    inside = np.all((queries>=0)&(queries<=1), axis=1)
    on = np.any((queries==0)|(queries==1), axis=1)&inside
    np.testing.assert_array_equal(ClosedMeshClassifier(v,f).classify(queries), np.where(on,0,np.where(inside,1,-1)))
    closest, ids, distances = TriangleAABBTree(v,f).get_closest_points(queries)
    expected_out = np.clip(queries[~inside],0,1)
    np.testing.assert_allclose(closest[~inside], expected_out, atol=1e-14)
    np.testing.assert_allclose(distances[~inside], np.sum((queries[~inside]-expected_out)**2,axis=1), atol=1e-14)
    np.testing.assert_allclose(distances[inside], np.min(np.minimum(queries[inside],1-queries[inside]),axis=1)**2, atol=1e-14)
    assert np.all((ids >= 0)&(ids < len(f)))
    with pytest.raises(ValueError, match="closed"):
        ClosedMeshClassifier(v, f[:-1])


def test_grid_reduction_preserves_exact_voxel_occupancy():
    """Point_set_processing_3/grid_simplification_example.cpp；覆盖负坐标和格边界。"""
    from sindre_cgal.reconstruction import pointset_reduction

    rng = np.random.default_rng(1298)
    samples = rng.integers(-256,256,(11000,3))/64
    before = samples.copy()
    filtered = pointset_reduction(samples, spacing=.5)
    np.testing.assert_array_equal(samples, before)
    original = set(map(tuple, samples))
    assert all(tuple(p) in original for p in filtered)
    cells_in = np.unique(np.floor(samples/.5),axis=0)
    cells_out = np.unique(np.floor(filtered/.5),axis=0)
    assert len(filtered) == len(cells_out) < len(samples)
    np.testing.assert_array_equal(cells_out,cells_in)


def test_hierarchy_reduction_controls_original_row_and_remains_spatially_distributed():
    """Point_set_processing_3/hierarchy_simplification_example.cpp。"""
    from sindre_cgal.reconstruction import get_pointset_hierarchy_indices

    x,y = np.meshgrid(np.arange(64)/8, np.arange(40)/8)
    samples = np.column_stack((x.ravel(), y.ravel(), np.zeros(x.size)))
    ids = get_pointset_hierarchy_indices(samples, cluster_size=12)
    assert ids.dtype == np.int32 and np.all(np.diff(ids)>0)
    assert 32 < len(ids) < len(samples)//2
    assert np.all((0 <= ids)&(ids < len(samples)))
    p = samples[ids]
    nearest = np.min(np.linalg.norm(samples[:,None,:]-p[None,:,:], axis=2),axis=1)
    assert np.max(nearest) < .8
    labels = np.arange(len(samples),dtype=np.int32)*3
    assert np.all(labels[ids] == 3*ids)


def test_average_spacing_matches_distance_model_on_nonuniform_curve():
    """Point_set_processing_3/average_spacing_example.cpp；确认线性距离单位。"""
    from sindre_cgal.pointset_scales import get_average_point_spacing

    points = np.column_stack((np.arange(101)**2/256, np.arange(101)/16))
    d = np.linalg.norm(points[:,None,:]-points[None,:,:],axis=2)
    k=7
    expected = np.sort(d,axis=1)[:, :k+1].mean()
    assert get_average_point_spacing(points,k) == pytest.approx(expected, rel=1e-13)
    assert get_average_point_spacing(points*256+8,k) == pytest.approx(256*expected, rel=1e-13)


def _surface_grid():
    x,y=np.meshgrid(np.linspace(0,3,19),np.linspace(0,2,15))
    return np.column_stack((x.ravel(),y.ravel(),np.zeros(x.size)))


def test_advancing_front_surface_area_disk_topology_and_rank_failure():
    """Advancing_front_surface_reconstruction：reconstruction_fct.cpp / lowdim.cpp。"""
    from sindre_cgal.reconstruction import advancing_front_surface_reconstruction

    points = _surface_grid()
    faces = advancing_front_surface_reconstruction(points)
    tri = points[faces]
    cross = np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
    assert np.all(np.linalg.norm(cross,axis=1)>0)
    assert np.linalg.norm(cross,axis=1).sum()/2 == pytest.approx(6, abs=1e-10)
    edge, orientation = _edge_incidence(faces)
    assert set(edge.values()) == {1,2}
    assert all(orientation[k] == 0 for k,n in edge.items() if n==2)
    assert len(np.unique(faces))-len(edge)+len(faces)==1
    with pytest.raises(ValueError,match="collinear"):
        advancing_front_surface_reconstruction(np.column_stack((np.arange(8),np.zeros((8,2)))))


def test_scale_space_preserves_indexed_samples_and_improves_known_plane():
    """Scale_space_reconstruction_3/scale_space_advancing_front.cpp。"""
    from sindre_cgal.reconstruction import scale_space_surface_reconstruction

    points = _surface_grid()
    points[:,2] = .2*points[:,0]-.3*points[:,1]+np.random.default_rng(190).normal(0,.019,len(points))
    copy = points.copy()
    out, faces = scale_space_surface_reconstruction(points, smoothing_radius=.42, iterations=3)
    np.testing.assert_array_equal(points, copy)
    assert out.shape == points.shape and np.isfinite(out).all()
    def residual(p):
        return p[:, 2] - .2 * p[:, 0] + .3 * p[:, 1]

    assert np.linalg.norm(residual(out)) < .42*np.linalg.norm(residual(points))
    assert np.max(np.linalg.norm(out[:,:2]-points[:,:2],axis=1)) < .08
    assert np.all((faces>=0)&(faces<len(out)))
    area = np.linalg.norm(np.cross(out[faces[:,1]]-out[faces[:,0]],out[faces[:,2]]-out[faces[:,0]]),axis=1)
    assert np.isfinite(area).all() and np.all(area>0)
    assert area.sum()/2 == pytest.approx(6*np.sqrt(1.13),rel=.08)


def test_poisson_reconstructs_noisy_ellipsoid_geometry_not_only_nonempty():
    """Poisson_surface_reconstruction_3/poisson_reconstruction_function.cpp。"""
    from sindre_cgal.reconstruction import poisson_surface_reconstruction

    i = np.arange(260)+.5
    z = 1-2*i/len(i)
    theta = np.pi*(3-np.sqrt(5))*i
    r = np.sqrt(1-z*z)
    unit = np.column_stack((r*np.cos(theta), r*np.sin(theta), z))
    axes = np.array([1., .8, .6])
    points = unit*axes + .006*np.random.default_rng(851).normal(size=unit.shape)
    normals = unit/axes
    v, f = poisson_surface_reconstruction(points, normals)
    assert np.quantile(np.abs(np.linalg.norm(v/axes,axis=1)-1), .95) < .06
    edges, direction = _edge_incidence(f)
    assert set(edges.values()) == {2} and not any(direction.values())
    assert len(np.unique(f)) == len(v)
    assert len(v)-len(edges)+len(f) == 2
    volume = np.einsum("ij,ij->i", v[f[:,0]], np.cross(v[f[:,1]],v[f[:,2]])).sum()/6
    assert abs(volume) == pytest.approx(4*np.pi*np.prod(axes)/3, rel=.15)
