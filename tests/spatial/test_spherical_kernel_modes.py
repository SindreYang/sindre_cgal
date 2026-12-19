import numpy as np
import pytest

from sindre_cgal import spherical_kernel as sk


def test_exact_spherical_circle_arc_and_triple_intersections():
    sphere = sk.Sphere3.from_center([0., 0., 0.], 5.)
    zplane = sk.Plane3.from_equation([0.,0.,1.,0.])
    yplane = sk.Plane3.from_equation([0.,1.,0.,0.])
    eq = sk.Circle3.from_center([0.,0.,0.], 5., [0.,0.,1.])
    meridian = sk.Circle3.from_center([0.,0.,0.], 5., [0.,1.,0.])
    a = sk.CircularArc3.from_points([[5.,0.,0.], [0.,5.,0.], [-5.,0.,0.]])
    assert [item[0] for item in sk.intersect(eq,zplane)] == ["circle"]
    assert len(sk.intersect(eq,meridian)) == 2
    assert len(sk.intersect(a,yplane)) == 2
    assert len(sk.intersect(a,sk.CircularArc3.full_circle(meridian))) == 2
    solutions = [x[1] for x in sk.intersect(sphere, zplane, yplane)]
    assert len(solutions) == 2 and all(sphere.has_on(x) and eq.has_on(x) for x in solutions)
    a,b = sorted(solutions, key=lambda p: p.get_coordinates()[0])
    assert a.compare(b, 0) == -1 and a.compare(b, -1) == -1
    assert a.compare(b, 1) == 0
    assert sphere.bounded_side(sk.SphericalPoint3.from_coordinates([0.,0.,0.])) == 1


def test_cartesian_and_theta_extrema_normal_and_bipolar_circles():
    sphere = sk.Sphere3.from_center([0.,0.,0.], 5.)
    circle = sk.Circle3.from_center([3.,0.,0.], 4., [1.,0.,0.])
    bipolar = sk.Circle3.from_center([0.,0.,0.], 5., [1.,0.,0.])
    assert sk.get_circle_type(circle, sphere) == "normal"
    assert sk.get_circle_type(bipolar, sphere) == "bipolar"
    assert circle.bounded_side(sk.SphericalPoint3.from_coordinates([3.,0.,0.])) == 1
    for axis, expected in enumerate([(3,3), (-4,4), (-4,4)]):
        a,b = circle.get_extrema(axis)
        np.testing.assert_allclose([a.get_coordinates()[axis], b.get_coordinates()[axis]], expected)
        assert circle.has_on(a) and circle.has_on(b)
    ends = circle.get_theta_extrema(sphere)
    assert all(circle.has_on(p) for p in ends)
    with pytest.raises(ValueError, match="bipolar"):
        bipolar.theta_monotone(sphere)


def test_theta_decomposition_local_orders_split_and_meridian_guard():
    sphere = sk.Sphere3.from_center([0.,0.,0.], 5.)
    circle = sk.Circle3.from_center([3.,0.,0.], 4., [1.,0.,0.])
    pieces = circle.theta_monotone(sphere)
    assert len(pieces) == 2 and all(x.is_theta_monotone(sphere) for x in pieces)
    upper = sk.SphericalPoint3.from_coordinates([3.,0.,4.])
    meridian = sk.SphericalPoint3.from_coordinates([4.,0.,3.])
    top = next(p for p in pieces if p.has_on(upper))
    assert sk.compare_z_at_theta(meridian, top, sphere) == -1
    assert all(p.has_on(upper) for p in top.split(upper))
    with pytest.raises(ValueError, match="outside"):
        sk.compare_z_at_theta(sk.SphericalPoint3.from_coordinates([-5.,0.,0.]),top,sphere)

    eq = sk.Circle3.from_center([0.,0.,0.],5.,[0.,0.,1.])
    sloped = sk.Circle3.from_center([0.,0.,0.],5.,[0.,-1.,1.])
    same = sk.SphericalPoint3.from_coordinates([5.,0.,0.])
    a,b = eq.theta_monotone(sphere)[0],sloped.theta_monotone(sphere)[0]
    assert sk.compare_z_to_right(a,b,same,sphere) == -1
    assert sk.compare_z_to_right(a,b,same,sphere,left=True) == 1



@pytest.mark.parametrize("side", [1, -1])
def test_theta_meridian_on_both_sides_of_zero_and_at_exact_endpoints(side):
    sphere = sk.Sphere3.from_center([0.,0.,0.], 5.)
    circle = sk.Circle3.from_center([3.,0.,0.], 4., [1.,0.,0.])
    middle = sk.SphericalPoint3.from_coordinates([3.,0.,4.*side])
    other = sk.SphericalPoint3.from_coordinates([3.,0.,-4.*side])
    piece = next(a for a in circle.theta_monotone(sphere) if a.has_on(middle))
    assert sk.compare_z_at_theta(middle, piece, sphere) == 0
    assert sk.compare_z_at_theta(other, piece, sphere) == -side
    for critical in circle.get_theta_extrema(sphere):
        assert sk.compare_z_at_theta(critical, piece, sphere) == 0

    cap_plane = sk.Plane3.from_equation([0.,0.,1.,-3.*side])
    p, q = [h[1] for h in sk.intersect(piece, cap_plane)]
    lo, hi = (p, q) if p.compare(q, 1) < 0 else (q, p)
    start, end = (hi, lo) if side > 0 else (lo, hi)
    short = sk.CircularArc3.from_circle(circle, start, end)
    assert short.is_theta_monotone(sphere) and short.has_on(middle)
    assert sk.compare_z_at_theta(middle, short, sphere) == 0
    assert sk.compare_z_at_theta(other, short, sphere) == -side
    for endpoint in (start, end):
        assert sk.compare_z_at_theta(endpoint, short, sphere) == 0

    # 两条经线分别位于 θ=0 两侧，并严格位于短弧经度范围内。
    for y in (-1., 1.):
        cut = sk.Plane3.from_equation([0.,1.,0.,-y])
        [hit] = sk.intersect(piece, cut)
        assert sk.compare_z_at_theta(hit[1], short, sphere) == 0
    for y in (-4., 4.):
        outside = sk.SphericalPoint3.from_coordinates([3.,y,0.])
        with pytest.raises(ValueError, match="outside"):
            sk.compare_z_at_theta(outside, short, sphere)
    with pytest.raises(ValueError, match="away from either pole"):
        sk.compare_z_at_theta(sk.SphericalPoint3.from_coordinates([0.,0.,5.]), short, sphere)
