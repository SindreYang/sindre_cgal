"""精确凸分解的体积、凸性和分块内部不相交回归。"""

from itertools import combinations
from itertools import product

import numpy as np
import pytest

from sindre_cgal.convex_decomposition import approximate_convex_cover, decompose_convex_pieces


def voxel_shell(cells):
    """仅提取解析体素并集的外壳，不用于被测分解。"""
    cells = {tuple(c) for c in cells}
    ids, faces = {}, []
    for cell in sorted(cells):
        for axis in range(3):
            lateral = [(axis+1) % 3, (axis+2) % 3]
            for sign in (-1, 1):
                neighbour = list(cell)
                neighbour[axis] += sign
                if tuple(neighbour) in cells:
                    continue
                vertices = []
                for step in [(0, 0), (1, 0), (1, 1), (0, 1)]:
                    p = list(cell)
                    p[axis] += sign > 0
                    for j in range(2):
                        p[lateral[j]] += step[j]
                    p = tuple(p)
                    vertices.append(ids.setdefault(p, len(ids)))
                tri = [[vertices[0], vertices[1], vertices[2]],
                       [vertices[0], vertices[2], vertices[3]]]
                faces.extend(tri if sign > 0 else [t[::-1] for t in tri])
    return np.array(list(ids), dtype=float), np.array(faces)


def signed_volume(mesh):
    v, f = mesh
    a, b, c = (v[f]-v[0]).transpose(1, 0, 2)
    return np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6


def planes(mesh):
    v, f = mesh
    a, b, c = v[f].transpose(1, 0, 2)
    n = np.cross(b-a, c-a)
    assert (np.linalg.norm(n, axis=1) > 0).all()
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    return a, n


def inside_halfspaces(mesh, queries, *, tol):
    a, n = planes(mesh)
    residual = queries @ n.T - np.einsum("ij,ij->i", a, n)
    return (residual <= tol).all(axis=1)


def separated(left, right):
    """凸多面体的分离轴：两侧面法线及一左一右的各边叉积。"""
    vl, fl = left
    vr, fr = right
    na, nb = planes(left)[1], planes(right)[1]
    ea = np.unique(np.sort(np.vstack([fl[:, [0, 1]], fl[:, [1, 2]], fl[:, [2, 0]]]), axis=1), axis=0)
    eb = np.unique(np.sort(np.vstack([fr[:, [0, 1]], fr[:, [1, 2]], fr[:, [2, 0]]]), axis=1), axis=0)
    ea, eb = vl[ea[:, 1]]-vl[ea[:, 0]], vr[eb[:, 1]]-vr[eb[:, 0]]
    axes = np.vstack([na, nb, np.cross(ea[:, None], eb[None]).reshape(-1, 3)])
    length = np.linalg.norm(axes, axis=1)
    axes = axes[length > 1e-12] / length[length > 1e-12, None]
    la, ra = vl @ axes.T, vr @ axes.T
    return ((la.max(axis=0) <= ra.min(axis=0) + 1e-9)
            | (ra.max(axis=0) <= la.min(axis=0) + 1e-9)).any()


def test_convex_tetrahedron_one_piece():
    v = np.eye(4, 3, k=-1)
    f = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    pieces = decompose_convex_pieces((v, f))
    assert len(pieces) == 1
    assert signed_volume(pieces[0]) == pytest.approx(1/6)
    assert inside_halfspaces(pieces[0], v, tol=1e-10).all()


@pytest.mark.parametrize("cells,shear", [
    ([(0, 0, 0), (1, 0, 0), (0, 1, 0)], False),
    ([(0, 0, 0), (1, 0, 0), (2, 0, 0), (0, 1, 0), (2, 1, 0)], True),
    ([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], True),
    ([(i, j, 0) for i in range(3) for j in range(3) if (i, j) != (1, 1)], False),
])
def test_nonconvex_partition_volume_coverage_nonoverlap(cells, shear):
    v, f = voxel_shell(cells)
    mat = np.eye(3) if not shear else np.array([[1, .25, -.125], [0, 1, .5], [0, 0, 1]])
    shift = np.zeros(3) if not shear else np.array([.5, -3, 2.25])
    vertices = v @ mat + shift
    original = vertices.copy(), f.copy()
    pieces = decompose_convex_pieces((vertices, f))
    assert len(pieces) >= 2
    for a, b in pieces:
        assert a.dtype == np.float64 and b.dtype == np.int32
        assert signed_volume((a, b)) > 0
        assert inside_halfspaces((a, b), a, tol=1e-9).all()
    assert sum(signed_volume(piece) for piece in pieces) == pytest.approx(len(cells))
    assert all(separated(a, b) for a, b in combinations(pieces, 2))
    # 密采样复查 L/U 形体及三维凹角的覆盖，不允许填入缺块。
    grid = np.array(list(product(*(np.arange(-.337, hi+1, .197) for hi in v.max(axis=0)))))
    expected = [tuple(cell) in cells for cell in np.floor(grid).astype(int)]
    q = grid @ mat + shift
    observed = np.column_stack([inside_halfspaces(piece, q, tol=1e-10) for piece in pieces])
    np.testing.assert_array_equal(observed.any(axis=1), expected)
    np.testing.assert_array_equal(vertices, original[0])
    np.testing.assert_array_equal(f, original[1])


@pytest.mark.parametrize("bad", ["empty", "open", "inward", "isolate", "duplicate",
                                   "degenerate", "separate", "nonfinite", "out_of_range", "float_faces"])
def test_invalid_shells_rejected(bad):
    v, f = voxel_shell([(0, 0, 0)])
    if bad == "empty":
        v, f = np.empty((0, 3)), np.empty((0, 3), dtype=int)
    elif bad == "open":
        f = f[:-1]
    elif bad == "inward":
        f = f[:, ::-1]
    elif bad == "isolate":
        v = np.vstack([v, [3, 3, 3]])
    elif bad == "duplicate":
        v[0] = v[1]
    elif bad == "degenerate":
        f[0, 0] = f[0, 1]
    elif bad == "separate":
        v, f = np.vstack([v, v+2]), np.vstack([f, f+len(v)])
    elif bad == "nonfinite":
        v[0, 0] = np.inf
    elif bad == "out_of_range":
        f[0, 0] = 10**12
    elif bad == "float_faces":
        f = f.astype(float)
    with pytest.raises(ValueError):
        decompose_convex_pieces((v, f))


def test_approximate_convex_cover_with_one_hull_uses_exact_convex_geometry():
    v=np.eye(4,3,k=-1)
    f=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])
    hulls=approximate_convex_cover((v,f),max_parts=1,max_voxels=512)
    assert len(hulls)==1
    assert signed_volume(hulls[0])==pytest.approx(1./6.)
    assert inside_halfspaces(hulls[0],v,tol=1e-10).all()


def test_single_approximate_hull_outward_normalization_preserves_user_input_contract():
    vertices = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    perm = np.array([3, 1, 0, 2])
    shuffled = vertices[perm] * [2., 4., 8.] + [1024., -256., 32.]
    remapped = np.argsort(perm)[faces[::-1]]
    before_faces = remapped.copy()
    hull, = approximate_convex_cover((shuffled, remapped), max_parts=1, max_voxels=512)
    assert signed_volume((hull[0] - shuffled[0], hull[1])) == pytest.approx(64. / 6.)
    assert inside_halfspaces(hull, shuffled, tol=1e-10).all()
    np.testing.assert_array_equal(remapped, before_faces)
    with pytest.raises(ValueError, match="outward"):
        approximate_convex_cover((shuffled, remapped[:, [0, 2, 1]]), max_parts=1, max_voxels=512)


@pytest.mark.parametrize("split", ["concavity","midpoint"])
@pytest.mark.parametrize("refit", [True,False])
def test_approximate_nonconvex_parameter_modes_and_output_contract(split,refit):
    v,f=voxel_shell([(0,0,0),(1,0,0),(2,0,0),(0,1,0),(0,2,0),(0,0,1)])
    before=v.copy(),f.copy()
    hulls=approximate_convex_cover((v,f),max_parts=3,max_depth=3,max_voxels=8000,
        volume_error=.08,split=split,refit=refit)
    assert 1<=len(hulls)<=3
    for hull in hulls:
        assert hull[0].dtype==np.float64 and hull[1].dtype==np.int32
        assert signed_volume(hull)>0
        assert inside_halfspaces(hull,hull[0],tol=2e-8).all()
    np.testing.assert_array_equal(v,before[0])
    np.testing.assert_array_equal(f,before[1])


def test_depth_zero_keeps_a_single_approximate_hull():
    v,f=voxel_shell([(0,0,0),(1,0,0),(0,1,0),(0,0,1)])
    hulls=approximate_convex_cover((v,f),max_parts=4,max_depth=0,refit=False,
                                   max_voxels=1728,volume_error=.0)
    assert len(hulls)==1
    assert inside_halfspaces(hulls[0],v,tol=2e-8).all()


@pytest.mark.parametrize("options",[
    {"max_parts":0},{"max_depth":-1},{"max_voxels":511},{"refit":"yes"},
    {"volume_error":-0.1},{"split":"bad"},
])
def test_approximate_parameter_validation(options):
    v=np.eye(4,3,k=-1)
    f=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])
    with pytest.raises((ValueError,TypeError)):
        approximate_convex_cover((v,f),**options)
