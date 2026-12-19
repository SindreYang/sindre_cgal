import numpy as np
import pytest

from sindre_cgal import circular_kernel as ck


def test_six_native_intersections_include_finite_clipping_and_overlap():
    segment = ck.LineArc2.from_points([[-2., 0.], [0., 0.]])
    other = ck.LineArc2.from_points([[-1., 0.], [2., 0.]])
    line = ck.Line2.from_points([[-2., 0.], [2., 0.]])
    circle = ck.Circle2.from_center([0., 0.], 1.)
    top = ck.CircularArc2.from_points([[1., 0.], [0., 1.], [-1., 0.]])
    assert [x[0] for x in ck.intersect(segment, other)] == ["line_arc"]
    assert [x[0] for x in ck.intersect(line, segment)] == ["line_arc"]
    assert [x[0] for x in ck.intersect(top, circle)] == ["arc"]
    assert len(ck.intersect(top, line)) == 2
    assert len(ck.intersect(top, segment)) == 1
    assert len(ck.intersect(segment, circle)) == 1
    x = ck.intersect(top, segment)[0][1]
    np.testing.assert_allclose(x.get_coordinates(), [-1,0])
    assert top.has_on(x)


def test_arc_split_monotonicity_extrema_and_reusable_root():
    circle = ck.Circle2.from_center([0.,0.], 1.)
    full = ck.CircularArc2.full_circle(circle)
    for axis in (0,1):
        a,b = circle.get_extrema(axis)
        assert a.get_coordinates()[axis] == -1 and b.get_coordinates()[axis] == 1
    upper = ck.CircularArc2.from_points([[1.,0.], [0.,1.], [-1.,0.]])
    q = ck.CircularPoint2.from_coordinates([0.,1.])
    pieces = upper.split(q)
    assert upper.overlaps(pieces[0])
    assert any(upper.has_on(p) for section in pieces for p in section.get_endpoints())
    assert len(ck.get_monotone_arcs(full)) == 2
    quarter = ck.get_monotone_arcs(full, both_axes=True)
    assert len(quarter) == 4 and all(p.is_x_monotone() and p.is_y_monotone() for p in quarter)
    assert upper.in_x_range(q)
    assert not upper.in_x_range(ck.CircularPoint2.from_coordinates([2.,1.]))
    assert ck.compare_y_at_x(ck.CircularPoint2.from_coordinates([0.,0.]), upper) == -1
    with pytest.raises(ValueError, match="interior"):
        upper.split(ck.CircularPoint2.from_coordinates([1.,0.]))


def test_local_y_order_is_at_right_not_original_curve_direction():
    a = ck.CircularArc2.from_points([[0.,0.], [1.,1.], [2.,0.]])
    b = ck.CircularArc2.from_points([[0.,0.], [1.,-1.], [2.,0.]])
    p = ck.CircularPoint2.from_coordinates([0.,0.])
    assert ck.compare_y_to_right(a,b,p) == 1
    assert ck.compare_y_to_right(b,a,p) == -1
