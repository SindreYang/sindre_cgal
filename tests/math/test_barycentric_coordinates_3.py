"""CGAL 三维重心坐标的解析、边界及拓扑回归。"""

import numpy as np
import pytest

from sindre_cgal.barycentric_coordinates_3 import get_polyhedron_barycentric_coordinates
from sindre_cgal.barycentric_coordinates_3 import get_tetrahedron_barycentric_coordinates


TET = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
TET_F = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])

CUBE = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                 [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], dtype=float)
CUBE_F = np.array([[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7],
                   [0, 1, 5], [0, 5, 4], [1, 2, 6], [1, 6, 5],
                   [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7]])

METHODS = ["mean_value", "discrete_harmonic", "wachspress"]


@pytest.mark.parametrize("order", [[0, 1, 2, 3], [3, 1, 2, 0]])
def test_tetrahedral_signed_coordinates(order):
    q = np.array([[.25, .25, .25], [.125, .25, .5], [0, .25, .5], [2, -1, .5]])
    answer = np.column_stack((1-q.sum(axis=1), q))
    w = get_tetrahedron_barycentric_coordinates(TET[order], q)
    np.testing.assert_array_equal(w, answer[:, order])
    np.testing.assert_array_equal(w @ TET[order], q)


def test_tetrahedral_exact_volume_and_empty_queries():
    v = TET * 1e-150  # 非零体积在普通 double 中下溢。
    w = get_tetrahedron_barycentric_coordinates(v, [[2.5e-151]*3])
    np.testing.assert_allclose(w, [[.25]*4], rtol=1e-12)
    assert get_tetrahedron_barycentric_coordinates(v, np.empty((0, 3))).shape == (0, 4)


@pytest.mark.parametrize("method", METHODS)
def test_tet_cage_analytic_interior_and_boundary(method):
    q = np.array([[.25, .25, .25], [.125, .25, .125], [.125, .25, 0],
                  [.5, 0, 0], [0, 1, 0], [.75, .75, 0]])
    w = get_polyhedron_barycentric_coordinates((TET, TET_F), q, method=method)
    np.testing.assert_allclose(w[:-1], np.column_stack((1-q[:-1].sum(axis=1), q[:-1])), atol=2e-10)
    assert np.isnan(w[-1]).all()


@pytest.mark.parametrize("method", METHODS)
def test_cube_interior_and_actual_coplanar_face(method):
    q = np.array([[.5, .5, .5], [.2, .3, .4], [.25, .75, 0], [2, .5, 0]])
    w = get_polyhedron_barycentric_coordinates((CUBE, CUBE_F), q, method=method)
    np.testing.assert_allclose(w[:-1] @ CUBE, q[:-1], atol=1e-8)
    np.testing.assert_allclose(w[:-1].sum(axis=1), 1, atol=1e-10)
    assert np.min(w[:-1]) >= -1e-10
    np.testing.assert_array_equal(w[2], [.25, 0, .25, .5, 0, 0, 0, 0])
    assert np.isnan(w[-1]).all()
    if method == "wachspress":
        xyz = np.prod(np.where(CUBE, q[1], 1-q[1]), axis=1)
        np.testing.assert_allclose(w[1], xyz, atol=1e-10)


def concave_cage():
    # 将顶面向内凹成四面锥；上下两个空间位置仅一个属于笼内。
    v = np.vstack((CUBE, [.5, .5, .45]))
    f = np.vstack((CUBE_F[:2], CUBE_F[4:],
                   [[4, 5, 8], [5, 6, 8], [6, 7, 8], [7, 4, 8]]))
    return v, f


def test_concave_mean_value_and_convex_only_methods():
    cage = concave_cage()
    q = np.array([[.37, .41, .3], [.51, .49, .8], [.5, .5, .45]])
    w = get_polyhedron_barycentric_coordinates(cage, q)
    np.testing.assert_allclose(w[0] @ cage[0], q[0], atol=1e-9)
    assert np.isnan(w[1]).all()
    np.testing.assert_array_equal(w[2], [0]*8+[1])
    for method in METHODS[1:]:
        with pytest.raises(ValueError, match="convex"):
            get_polyhedron_barycentric_coordinates(cage, q, method=method)


@pytest.mark.parametrize("case", ["open", "inward", "disconnected", "isolated", "duplicate",
                                   "degenerate", "out_of_range", "floating", "nonfinite"])
def test_invalid_cages(case):
    v, f = CUBE.copy(), CUBE_F.copy()
    if case == "open":
        f = f[:-1]
    elif case == "inward":
        f = f[:, ::-1]
    elif case == "disconnected":
        v, f = np.vstack((v, v+3)), np.vstack((f, f+len(v)))
    elif case == "isolated":
        v = np.vstack((v, [2, 3, 4]))
    elif case == "duplicate":
        v[1] = v[0]
    elif case == "degenerate":
        f[0, 0] = f[0, 1]
    elif case == "out_of_range":
        f[0, 0] = 10**12
    elif case == "floating":
        f = f.astype(float)
    elif case == "nonfinite":
        v[0, 0] = np.inf
    with pytest.raises(ValueError):
        get_polyhedron_barycentric_coordinates((v, f), [[.5, .5, .5]])


def test_empty_queries_invalid_method_or_arguments():
    assert get_polyhedron_barycentric_coordinates((TET, TET_F), np.empty((0, 3))).shape == (0, 4)
    with pytest.raises(ValueError):
        get_polyhedron_barycentric_coordinates((TET, TET_F), [[0, 0, 0]], method="foo")
    with pytest.raises(ValueError):
        get_polyhedron_barycentric_coordinates((TET, TET_F), [[0, 0, np.nan]])
    with pytest.raises(ValueError):
        get_tetrahedron_barycentric_coordinates(TET*[1,1,0], [[0, 0, 0]])
    with pytest.raises(ValueError):
        get_tetrahedron_barycentric_coordinates(TET[:3], [[0, 0, 0]])


def test_concave_mean_value_reports_upstream_coplanar_singularity():
    vertices, faces = concave_cage()
    vertices[-1, 2] = .5
    # z = 1-y 是南侧凹三角面的支撑平面，此点在笼内但不在该三角面上。
    with pytest.raises(RuntimeError, match="extended face plane"):
        get_polyhedron_barycentric_coordinates((vertices, faces), [[.5, .75, .25]])


@pytest.mark.parametrize("method", ["mean_value", "discrete_harmonic", "wachspress"])
def test_native_edge_case_policy_projects_only_to_actual_cage_face(method):
    from sindre_cgal.barycentric_coordinates_3 import get_polyhedron_boundary_coordinates

    vertices = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    mesh = (vertices, faces)
    q = [[.2, .3, 5e-11]]
    w = get_polyhedron_barycentric_coordinates(mesh, q, method=method, policy="fast_with_edge_cases")
    np.testing.assert_allclose(w, [[.5, .2, .3, 0.]], atol=1e-8)
    sign, weights = get_polyhedron_boundary_coordinates(mesh, [[.2, .3, 0], q[0], [2, .2, 0]])
    assert sign.tolist() == [0, 1, -1]
    np.testing.assert_allclose(weights[0], [.5, .2, .3, 0.], atol=1e-8)
    assert np.isnan(weights[1:]).all()


def test_cage_extrapolation_is_opt_in_signed_and_rejects_supporting_planes():
    vertices = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    mesh = (vertices, faces)
    q = [[1.2, 0.15, 0.2]]
    assert np.isnan(get_polyhedron_barycentric_coordinates(mesh, q)).all()
    w = get_polyhedron_barycentric_coordinates(mesh, q, extrapolate=True)
    assert np.any(w < 0)
    np.testing.assert_allclose(w @ vertices, q, atol=1e-8)
    with pytest.raises(ValueError, match="supporting plane"):
        get_polyhedron_barycentric_coordinates(mesh, [[2, .2, 0]], extrapolate=True)
