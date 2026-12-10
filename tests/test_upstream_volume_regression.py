"""参照 CGAL 6.2.1 官方体网格示例的独立数组回归；夹具均在测试内生成。"""

from collections import Counter
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.point_geometry import convex_hull_indices
from compas_cgal.point_geometry import tetrahedralize_points
from compas_cgal.tetrahedral_remeshing import remesh_tetrahedra
from compas_cgal.volume_meshing import tetrahedralize_closed_surface


def _tet_volumes(vertices, cells):
    a, b, c, d = vertices[cells].transpose(1, 0, 2)
    return np.linalg.det(np.stack([b-a, c-a, d-a], axis=1)) / 6


def _boundary(cells):
    counts = Counter(tuple(sorted(f)) for tet in cells for f in combinations(tet, 3))
    assert set(counts.values()) <= {1, 2}
    return {f for f, count in counts.items() if count == 1}


def _assert_closed(faces):
    edges = Counter(e for f in faces for e in combinations(sorted(f), 2))
    assert set(edges.values()) == {2}


def _cloud():
    """非共球整数点集：外部为轴截距不等的直三面体，内含普通和可隐藏站点。"""
    return np.array([[0, 0, 0], [12, 0, 0], [0, 13, 0], [0, 0, 14],
                     [1, 2, 3], [3, 2, 1], [2, 2, 1], [1, 1, 1]], dtype=float)


@pytest.mark.parametrize("regular", [False, True])
def test_triangulation_3_official_examples_empty_power_ball(regular):
    """simplex.cpp / regular_3.cpp：逐个验独立空球与隐藏站点。"""
    points = _cloud()
    w = np.array([0, 0, 0, 0, -1000, 2, -1, 1], dtype=float) if regular else np.zeros(len(points))
    cells = tetrahedralize_points(points, weights=w if regular else None)
    volumes = _tet_volumes(points, cells)
    assert (volumes > 0).all()
    assert volumes.sum() == pytest.approx(12*13*14/6)
    assert len(_boundary(cells)) == 4
    if regular:
        assert 4 not in cells
    else:
        assert set(cells.ravel()) == set(range(len(points)))
    for indices in cells:
        xyz = points[indices]
        lift = np.sum(xyz**2, axis=1) - w[indices]
        center = np.linalg.solve(2*(xyz[1:] - xyz[0]), lift[1:] - lift[0])
        power = np.sum((points-center)**2, axis=1) - w
        assert np.max(np.abs(power[indices] - power[indices[0]])) < 1e-8
        assert np.min(power - power[indices[0]]) >= -1e-8


def test_triangulation_3_official_examples_rank_two_has_no_volumes():
    """simple_triangulation_3.cpp：插入共面站点不能产生虚假三维体元。"""
    points = _cloud()
    points[:, 2] = 0
    with pytest.raises(ValueError, match="dimension|span|rank|coplanar"):
        tetrahedralize_points(points)


def _ellipsoid_vertices():
    """生成小型凸椭球，而不复制 CGAL 版权夹具。"""
    n = 30
    i = np.arange(n)
    z = 1 - 2*(i + .5)/n
    rho = np.sqrt(1-z*z)
    theta = np.pi * (3 - np.sqrt(5)) * i
    return np.column_stack([1.4*rho*np.cos(theta), .8*rho*np.sin(theta), z])


def _hull_shell(points):
    faces = convex_hull_indices(points)
    a, b, c = points[faces].transpose(1, 0, 2)
    # 椭球包围原点；显式检查统一外向，不依赖凸包输出的方向习惯。
    inward = np.einsum("ij,ij->i", np.cross(b-a, c-a), a) < 0
    faces[inward] = faces[inward][:, ::-1]
    return faces


def _shell_volume(vertices, faces):
    a, b, c = vertices[faces].transpose(1, 0, 2)
    return np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6


def test_mesh3_ellipsoid_boundary_volume_and_orientation():
    """mesh_implicit_ellipsoid.cpp：只测试绑定支持的离散多面体版本。"""
    p = _ellipsoid_vertices()
    faces = _hull_shell(p)
    v, t, regions, boundary, patches = tetrahedralize_closed_surface(
        (p, faces), cell_size=.49, facet_size=.39, facet_distance=.018,
        edge_size=.35, feature_angle=60, max_vertices=4000, seed=13,
    )
    assert len(v) > len(p)
    assert set(regions) == {1}
    assert patches.shape == (len(boundary),)
    volume = _tet_volumes(v, t)
    assert (volume > 0).all()
    assert volume.sum() == pytest.approx(_shell_volume(p, faces), rel=.09)
    assert {tuple(sorted(f)) for f in boundary} == _boundary(t)
    _assert_closed(boundary)
    assert _shell_volume(v, boundary) == pytest.approx(volume.sum(), abs=1e-9)


def test_tetrahedral_remeshing_official_sphere_style_protects_input_facets():
    """tetrahedral_remeshing_from_mesh.cpp：对独立球形输入重网格，核对保护边界。"""
    p = _ellipsoid_vertices()
    p = np.vstack([p, [0., 0., 0.]])
    t = tetrahedralize_points(p)
    original_faces = _boundary(t)
    original_coordinates = {tuple(sorted(map(tuple, p[list(f)]))) for f in original_faces}
    v, cells, materials = remesh_tetrahedra(p, t, .50, iterations=2)
    assert set(materials) == {1}
    refined_boundary = _boundary(cells)
    _assert_closed(refined_boundary)
    assert {tuple(sorted(map(tuple, v[list(f)]))) for f in refined_boundary} == original_coordinates
    volumes = _tet_volumes(v, cells)
    assert (volumes > 0).all()
    assert volumes.sum() == pytest.approx(_tet_volumes(p, t).sum(), abs=1e-10)


def test_regular_as_delaunay_zero_and_common_shift():
    """test_regular_as_delaunay_3.cpp：零权重与同一常量权重不改变普通剖分。"""
    points = _cloud()
    unweighted = {tuple(sorted(row)) for row in tetrahedralize_points(points)}
    for weight in (0.0, 7.0, -14.0):
        input_weights = np.full(len(points), weight)
        regular = tetrahedralize_points(points, weights=input_weights)
        assert {tuple(sorted(row)) for row in regular} == unweighted
        assert np.all(input_weights == weight)
