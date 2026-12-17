import numpy as np
import pytest

from sindre_cgal.solid_minkowski import get_minkowski_sum


def prism(polygon, triangles, depth=1., origin=(0., 0., 0.)):
    p = np.asarray(polygon, dtype=float)
    n = len(p)
    v = np.vstack([np.c_[p, np.zeros(n)], np.c_[p, np.full(n, depth)]]) + origin
    base = np.asarray(triangles)
    f = [*base[:, ::-1], *(base + n)]
    for i in range(n):
        j = (i + 1) % n
        f.extend([[i, j, j+n], [i, j+n, i+n]])
    return v, np.asarray(f)


def box(dx=1., dy=1., dz=1., origin=(0., 0., 0.)):
    return prism([(0, 0), (dx, 0), (dx, dy), (0, dy)], [(0, 1, 2), (0, 2, 3)], dz, origin)


def ell():
    return prism([(0, 0), (3, 0), (3, 1), (1, 1), (1, 3), (0, 3)],
                 [(0, 1, 3), (1, 2, 3), (0, 3, 5), (3, 4, 5)])


def volume(v, f):
    a, b, c = np.moveaxis((v - v[0])[f], 1, 0)
    return np.einsum('ij,ij->i', a, np.cross(b, c)).sum() / 6


@pytest.mark.parametrize("reverse", [False, True])
def test_sum_nonconvex_L_and_box_not_hull_or_union(reverse):
    a, b = ell(), box()
    v, f = get_minkowski_sum(*(b, a) if reverse else (a, b))
    np.testing.assert_allclose(v.min(axis=0), [0, 0, 0])
    np.testing.assert_allclose(v.max(axis=0), [4, 4, 2])
    assert volume(v, f) == pytest.approx(24)
    edges = np.stack([f, np.roll(f, -1, axis=1)], axis=-1).reshape(-1, 2)
    _, count = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    assert np.all(count == 2)
    assert np.any(np.all(v[:, :2] == [2, 2], axis=1))


def test_sum_box_offsets():
    a = box(1, 2, 3, (2.5, -10, 4))
    b = box(2, 4, .5, (-1, 4, .2))
    v, f = get_minkowski_sum(a, b)
    np.testing.assert_allclose(v.min(axis=0), [1.5, -6, 4.2])
    np.testing.assert_allclose(v.max(axis=0), [4.5, 0, 7.7])
    assert volume(v, f) == pytest.approx(63)


def test_sum_tetrahedra_scaling():
    v = np.vstack((np.zeros(3),np.eye(3)))
    f = np.array([[0,2,1], [0,1,3], [1,2,3], [2,0,3]])
    p, t = get_minkowski_sum((v, f), (v * 2, f))
    assert volume(p,t) == pytest.approx(27 / 6)


@pytest.mark.parametrize("alter", ["open", "inward", "isolated", "duplicate", "nonfinite"])
def test_invalid_inputs(alter):
    v, f = box()
    if alter == "open":
        f = f[:-1]
    elif alter == "inward":
        f = f[:, ::-1]
    elif alter == "isolated":
        v = np.vstack([v, [2, 2, 2]])
    elif alter == "duplicate":
        v = np.vstack([v, v[0]])
    else:
        v[0, 0] = np.nan
    with pytest.raises(ValueError):
        get_minkowski_sum((v, f), box())


@pytest.mark.parametrize("selection,expected,volume_selected", [
    ("closed", [True, True, False], True), ("open", [True, False, False], True), ("plane", [False, True, False], False),
])
def test_standard_nef_native_plane_clipping_is_not_extended_halfspace_builder(selection, expected, volume_selected):
    from sindre_cgal.solid_minkowski import NefSet

    a = NefSet.from_mesh(box())
    result = a.clip_plane([1., 0, 0, -.5], selection=selection)
    assert result.is_valid() and result < a
    np.testing.assert_array_equal(result.contains([[.75, .5, .5], [.5, .5, .5], [.25, .5, .5]]), expected)
    assert result.has_volume() is volume_selected


def test_bounded_minkowski_can_preserve_open_volume_marks():
    from sindre_cgal.solid_minkowski import NefSet

    whole = NefSet.from_mesh(box())
    open_box = whole.interior()
    shift = NefSet.from_points([[3, 0, 0]])
    answer = open_box.minkowski_sum(shift)
    query = [[3., .5, .5], [3.5, .5, .5], [4., .5, .5]]
    np.testing.assert_array_equal(answer.contains(query), [False, True, False])
    np.testing.assert_array_equal(answer.closure().contains(query), [True, True, True])
    assert open_box < whole and whole.contains([[0., .5, .5]]).item()


@pytest.mark.parametrize("feature,max_point", [
    ("point", [2., 1., 1.]), ("edge", [3., 1., 1.]), ("facet", [3., 2., 1.]), ("surface", [3., 2., 1.]),
])
def test_minkowski_lower_dimensional_point_edge_facet_surface(feature, max_point):
    from sindre_cgal.solid_minkowski import NefSet

    target = NefSet.from_mesh(box())
    if feature == "point":
        source = NefSet.from_points([[1, 0, 0]])
    elif feature == "edge":
        source = NefSet.from_segment([1, 0, 0], [2, 0, 0])
    elif feature == "facet":
        source = NefSet.from_facet([[1, 0, 0], [2, 0, 0], [2, 1, 0], [1, 1, 0]])
    else:
        source = NefSet.from_mesh(([[1, 0, 0], [2, 0, 0], [2, 1, 0], [1, 1, 0]], [[0, 1, 2], [0, 2, 3]]), open_surface=True)
    assert not source.has_volume()
    result = target.minkowski_sum(source)
    assert result.has_volume() and result.is_valid()
    p, t = result.to_polygon_mesh()
    np.testing.assert_allclose(p.min(axis=0), [1., 0., 0.])
    np.testing.assert_allclose(p.max(axis=0), max_point)
    dim = np.asarray(max_point) - [1, 0, 0]
    assert volume(p, t) == pytest.approx(np.prod(dim))
    assert not target.contains([[1.5, 0.5, 0.5]]).item()


def test_minkowski_preserves_cavity_shell_in_result():
    from sindre_cgal.solid_minkowski import NefSet

    outer = NefSet.from_mesh(box(10, 10, 10))
    inner = NefSet.from_mesh(box(6, 6, 6, (2, 2, 2))).interior()
    shell = outer - inner
    result = shell.minkowski_sum(NefSet.from_points([[1, 0, 0]]))
    np.testing.assert_array_equal(result.contains([[2, 1, 1], [4, 4, 4], [3, 4, 4]]), [True, False, True])
    v, f = result.to_polygon_mesh()
    assert volume(v, f) == pytest.approx(10**3-6**3)
    np.testing.assert_allclose(v.min(axis=0), [1., 0., 0.])


def test_multishell_minkowski_input_keeps_disconnected_components():
    from sindre_cgal.solid_minkowski import NefSet

    va, fa = box()
    vb, fb = box(origin=(4., 0, 0))
    two_shells = NefSet.from_mesh((np.vstack((va, vb)), np.vstack((fa, fb + len(va)))))
    result = two_shells.minkowski_sum(NefSet.from_mesh(box(.5, .5, .5)))
    np.testing.assert_array_equal(result.contains([[.4, .4, .4], [3, .4, .4], [4.4, .4, .4]]), [True, False, True])
    v, f = result.to_polygon_mesh()
    assert volume(v, f) == pytest.approx(2 * 1.5**3)
    assert two_shells.contains([[4.4, .4, .4]]).item()


def test_minkowski_invalid_dimensional_and_convexity_inputs():
    from sindre_cgal.solid_minkowski import NefSet
    from sindre_cgal.spatial_nef import SpatialNefSet

    p, q = NefSet.from_points([[0, 0, 0]]), NefSet.from_segment([0, 0, 0], [1, 0, 0])
    with pytest.raises(ValueError, match="three-dimensional volume"):
        p.minkowski_sum(q)
    with pytest.raises(ValueError, match="convex"):
        NefSet.from_facet([[0, 0, 0], [2, 0, 0], [2, 2, 0], [1, 1, 0], [0, 2, 0]])
    with pytest.raises(TypeError, match="bounded NefSet"):
        p.minkowski_sum(SpatialNefSet.complete())
    with pytest.raises(ValueError, match="nonempty valid"):
        NefSet.empty().minkowski_sum(NefSet.from_mesh(box()))
