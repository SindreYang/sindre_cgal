import numpy as np
import pytest

from compas_cgal.spherical_intersections import (
    intersect_circle_sphere,
    intersect_line_sphere,
    intersect_plane_sphere,
    intersect_spheres,
)


def test_sphere_pair_returns_circle_and_stable_normal():
    a, b = [0, 0, 0, 2], [2, 0, 0, 2]
    p, circles, same = intersect_spheres(a, b)
    assert not same and p.shape == (0, 3)
    np.testing.assert_allclose(circles, [[1, 0, 0, np.sqrt(3), 1, 0, 0]])
    np.testing.assert_array_equal(intersect_spheres(b, a)[1], circles)


@pytest.mark.parametrize("a,b,x", [
    ([0, 0, 0, 1], [2, 0, 0, 1], 1),
    ([0, 0, 0, 3], [2, 0, 0, 1], 3),
])
def test_sphere_tangency(a, b, x):
    p, c, same = intersect_spheres(a, b)
    np.testing.assert_allclose(p, [[x, 0, 0]])
    assert c.shape == (0, 7) and not same


@pytest.mark.parametrize("b,same", [
    ([0, 0, 0, 1], True), ([0, 0, 0, .5], False), ([4, 0, 0, 1], False),
])
def test_spheres_empty_and_coincident(b, same):
    p, c, result = intersect_spheres([0, 0, 0, 1], b)
    assert p.shape == (0, 3) and c.shape == (0, 7) and result is same


def test_near_tangent_spheres():
    for x, num in [(np.nextafter(2., 0.), (0, 1)), (2., (1, 0)), (np.nextafter(2., 3.), (0, 0))]:
        p, c, same = intersect_spheres([0, 0, 0, 1], [x, 0, 0, 1])
        assert (len(p), len(c)) == num and not same


def test_plane_sphere_arbitrary_normal_and_offset():
    sphere = [0, 0, 0, 3]
    p, c = intersect_plane_sphere([1, 2, 2, -3], sphere)
    assert len(p) == 0
    np.testing.assert_allclose(c, [[1/3, 2/3, 2/3, np.sqrt(8), 1/3, 2/3, 2/3]])
    np.testing.assert_array_equal(intersect_plane_sphere([-2, -4, -4, 6], sphere)[1], c)
    p, c = intersect_plane_sphere([0, 0, 2, -6], sphere)
    np.testing.assert_array_equal(p, [[0, 0, 3]])
    assert c.shape == (0, 7)
    p, c = intersect_plane_sphere([0, 0, 2, -7], sphere)
    assert p.shape == (0, 3) and c.shape == (0, 7)


def test_line_and_closed_segment_have_different_intersections():
    sphere = [0, 0, 0, 1]
    line = [[-1, 0, 0], [0, 0, 0]]
    p, m = intersect_line_sphere(line, sphere)
    np.testing.assert_array_equal(p, [[-1, 0, 0], [1, 0, 0]])
    np.testing.assert_array_equal(m, [1, 1])
    p, m = intersect_line_sphere(line, sphere, segment=True)
    np.testing.assert_array_equal(p, [[-1, 0, 0]])
    np.testing.assert_array_equal(m, [1])
    p, m = intersect_line_sphere([[2, 0, 0], [3, 0, 0]], sphere, segment=True)
    assert p.shape == (0, 3) and m.shape == (0,)
    p, m = intersect_line_sphere([[-1, 1, 0], [1, 1, 0]], sphere, segment=True)
    np.testing.assert_array_equal(p, [[0, 1, 0]])
    np.testing.assert_array_equal(m, [2])


def test_spatial_circle_is_not_a_disk_and_may_be_contained():
    c = [0, 0, 0, 1, 0, 0, 5]
    p, m, contained = intersect_circle_sphere(c, [1, 0, 0, 1])
    np.testing.assert_allclose(p, [[.5, -np.sqrt(.75), 0], [.5, np.sqrt(.75), 0]])
    np.testing.assert_array_equal(m, [1, 1])
    assert not contained
    p, m, contained = intersect_circle_sphere(c, [2, 0, 0, 1])
    np.testing.assert_array_equal(p, [[1, 0, 0]])
    np.testing.assert_array_equal(m, [2])
    assert not contained
    p, m, contained = intersect_circle_sphere([0, 0, 4, 3, 0, 0, -2], [0, 0, 0, 5])
    assert p.shape == (0, 3) and m.shape == (0,) and contained
    p, m, contained = intersect_circle_sphere(c, [0, 0, 0, .5])
    assert p.shape == (0, 3) and m.shape == (0,) and not contained


@pytest.mark.parametrize("scale", [1e-180, 1e180])
def test_extreme_but_representable_outputs(scale):
    p, c, same = intersect_spheres([0, 0, 0, scale], [scale, 0, 0, scale])
    np.testing.assert_allclose(c[0, :4]/scale, [.5, 0, 0, np.sqrt(.75)], rtol=1e-15)
    assert not same and p.shape == (0, 3)
    p, m = intersect_line_sphere([[-scale, scale/2, 0], [scale, scale/2, 0]], [0, 0, 0, scale])
    np.testing.assert_allclose(p/scale, [[-np.sqrt(.75), .5, 0], [np.sqrt(.75), .5, 0]], rtol=1e-15)
    np.testing.assert_array_equal(m, [1, 1])


@pytest.mark.parametrize("api,a,b", [
    (intersect_spheres, [0, 0, 0, 0], [0, 0, 0, 1]),
    (intersect_spheres, [0, 0, np.nan, 1], [0, 0, 0, 1]),
    (intersect_plane_sphere, [0, 0, 0, 6], [0, 0, 0, 1]),
    (intersect_line_sphere, [[1, 2, 3], [1, 2, 3]], [0, 0, 0, 1]),
    (intersect_line_sphere, [[1, 2], [1, 3]], [0, 0, 0, 1]),
    (intersect_circle_sphere, [0, 0, 0, 1, 0, 0, 0], [0, 0, 0, 1]),
    (intersect_circle_sphere, [0, 0, 0, -1, 0, 0, 1], [0, 0, 0, 1]),
])
def test_invalid_inputs(api, a, b):
    with pytest.raises(ValueError):
        api(a, b)


def test_coordinate_rounding_does_not_silently_merge_line_hits():
    c = float(2**60)
    with pytest.raises(RuntimeError, match="collapse"):
        intersect_line_sphere([[c, c, c], [c + 1024, c, c]], [c, c, c, 1])
