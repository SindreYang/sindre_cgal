"""闭合体网格生成、边界映射与输入校验。"""
from collections import Counter
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.volume_meshing import tetrahedralize_closed_surface


@pytest.fixture
def tetra():
    v = np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]], dtype=float)
    f = np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]], dtype=int)
    return v, f


def check_complex(v, cells, regions, boundary, patches):
    assert len(v) and len(cells) and len(boundary)
    assert v.dtype == np.float64 and cells.dtype == boundary.dtype == np.int32
    assert regions.shape == (len(cells),) and patches.shape == (len(boundary),)
    assert np.unique(regions).tolist() == [1]
    assert np.min(patches)>0
    assert np.unique(cells).tolist() == list(range(len(v)))
    all_facets = Counter()
    opposite = {}
    for cell in cells:
        for face in combinations(cell.tolist(), 3):
            key = tuple(sorted(face))
            all_facets[key] += 1
            opposite[key] = next(i for i in cell if i not in key)
    assert set(all_facets.values()) <= {1, 2}
    boundary_keys = [tuple(sorted(face)) for face in boundary]
    assert len(set(boundary_keys)) == len(boundary_keys)
    assert set(boundary_keys) == {f for f,n in all_facets.items() if n == 1}
    used_boundary_edges = Counter(tuple(sorted(e)) for f in boundary for e in combinations(f,2))
    assert set(used_boundary_edges.values()) == {2}
    p = v[boundary]
    q = v[[opposite[k] for k in boundary_keys]]
    n = np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0])
    assert np.all(np.sum(n*(q-p[:,0]),axis=1) < 0)
    pv = v[cells]
    volume6 = np.linalg.det(pv[:,1:] - pv[:,:1])
    assert np.all(volume6 > 0)
    return volume6.sum()/6


def test_tetrahedron_analytic_and_immutable(tetra):
    v, f = tetra
    saved_v, saved_f = v.copy(), f.copy()
    out = tetrahedralize_closed_surface(tetra, cell_size=.26)
    assert check_complex(*out) == pytest.approx(1/6, abs=1e-8)
    assert np.unique(out[-1]).size >= 4
    np.testing.assert_array_equal(v, saved_v)
    np.testing.assert_array_equal(f, saved_f)


def test_finer_tetrahedra_and_repeatable(tetra):
    a = tetrahedralize_closed_surface(tetra, cell_size=.3, seed=21)
    b = tetrahedralize_closed_surface(tetra, cell_size=.19, seed=21)
    assert len(b[1]) > len(a[1])
    c = tetrahedralize_closed_surface(tetra, cell_size=.3, seed=21)
    assert all(np.array_equal(x,y) for x,y in zip(a,c))


@pytest.mark.parametrize(
    "kwargs", [
        {"cell_size": 0}, {"cell_size": np.inf}, {"edge_size": -1},
        {"facet_distance": np.nan}, {"facet_angle": 35}, {"cell_radius_edge_ratio": 1},
        {"feature_angle": 180}, {"max_vertices": 3},
    ],
)
def test_invalid_quality(tetra, kwargs):
    with pytest.raises(ValueError, match="criteria"):
        tetrahedralize_closed_surface(tetra, **({"cell_size": .3} | kwargs))


def test_vertex_budget_is_not_partial_success(tetra):
    with pytest.raises(RuntimeError, match="maximal number of vertices"):
        tetrahedralize_closed_surface(tetra, cell_size=.08, max_vertices=4)


@pytest.mark.parametrize("case,match", [
    ("empty", "nonempty"), ("open", "closed"), ("inward", "outward"),
    ("degenerate", "Degenerate"), ("out_of_range", "range"), ("float_faces","integer"),
    ("isolated", "Isolated"), ("multiple_shells", "one connected"),
])
def test_invalid_boundary(tetra, case, match):
    v, f = tetra
    if case == "empty":
        v, f = v[:0], f[:0]
    elif case == "open":
        f = np.vstack([f[:3], [[1,2,4]]])
        v = np.vstack([v, [[0,0,-1]]])
    elif case == "inward":
        f = f[:, ::-1]
    elif case == "degenerate":
        f[0,0] = f[0,1]
    elif case == "out_of_range":
        f[0,0] = 900
    elif case == "float_faces":
        f = f.astype(float)
    elif case == "isolated":
        v = np.vstack([v, [[4,4,4]]])
    elif case == "multiple_shells":
        v = np.vstack([v, v+3])
        f = np.vstack([f, f+4])
    with pytest.raises(ValueError, match=match):
        tetrahedralize_closed_surface((v,f), cell_size=.3)


def test_self_intersecting_closed_shell():
    # 交叉的赤道环使上下锥壳相交；组合拓扑仍闭合。
    v = np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1.]])
    f = np.array([(a,b,4) for a,b in zip(range(4), (1,2,3,0))]
                 + [(b,a,5) for a,b in zip(range(4), (1,2,3,0))])
    with pytest.raises(ValueError, match="intersects itself"):
        tetrahedralize_closed_surface((v,f), cell_size=.3)
