import numpy as np
import pytest

from sindre_cgal.convex_hull_3 import ConvexHullHierarchy
from sindre_cgal.convex_hull_3 import convex_hulls_intersect
from sindre_cgal.convex_hull_3 import get_convex_hull_3
from sindre_cgal.convex_hull_3 import get_convex_hull_vertex_indices
from sindre_cgal.convex_hull_3 import get_extreme_point_indices
from sindre_cgal.convex_hull_3 import get_extreme_vertex_indices
from sindre_cgal.convex_hull_3 import is_strongly_convex_surface


TET = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
FACES = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)


@pytest.mark.parametrize("method", ["mesh", "typed", "indexed_soup"])
def test_native_hull_variants_and_low_dimension(method):
    assert get_convex_hull_3(np.empty((0, 3)), method=method).kind == "empty"
    point = get_convex_hull_3([[1, 0, 0], [1, 0, 0]], method=method)
    assert point.kind == "point" and point.vertex_indices.tolist() == [0]
    segment = get_convex_hull_3([[1, 0, 0], [2, 0, 0], [-3, 0, 0]], method=method)
    assert segment.kind == "segment" and set(segment.vertex_indices) == {1, 2}
    assert segment.faces.shape == (0, 3)

    triangle = get_convex_hull_3(TET[:3], method=method)
    assert triangle.kind == "triangle" and triangle.faces.shape == (1, 3)
    points = np.vstack((TET, TET[0], [.1, .2, .3]))
    hull = get_convex_hull_3(points, method=method)
    assert hull.kind == "polyhedron" and set(hull.vertex_indices) == set(range(4))
    assert hull.faces.shape == (4, 3)
    assert set(map(frozenset, hull.vertex_indices[hull.faces])) == set(map(frozenset, FACES))


def test_extrema_compare_native_point_and_face_queries():
    sites = np.vstack((TET, TET[0], [.1, .1, .1]))
    assert set(get_convex_hull_vertex_indices(sites)) == set(range(4))
    for coords, expected in [([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [1, 2, 3])]:
        assert get_extreme_point_indices(sites, coords).tolist() == expected
        assert get_extreme_vertex_indices(TET, FACES, coords).tolist() == expected
    assert is_strongly_convex_surface(TET, FACES)
    assert not is_strongly_convex_surface(TET, FACES[:, ::-1])
    with pytest.raises(ValueError):
        get_extreme_point_indices(TET, [[0, 0, 0]])
    with pytest.raises(ValueError):
        is_strongly_convex_surface(TET, FACES[:3])


def test_native_intersection_for_ranges_graphs_and_reusable_hierarchy():
    tangent = TET + [1, 0, 0]
    disjoint = TET + [2, 0, 0]
    assert convex_hulls_intersect(TET, tangent)
    assert not convex_hulls_intersect(TET, disjoint)
    assert convex_hulls_intersect(TET, tangent, left_faces=FACES, right_faces=FACES)
    assert not convex_hulls_intersect(TET, disjoint, left_faces=FACES, right_faces=FACES)
    assert not convex_hulls_intersect(TET, np.empty((0, 3)))
    built = ConvexHullHierarchy(TET)
    assert built.intersects(ConvexHullHierarchy(tangent))
    assert not built.intersects(ConvexHullHierarchy(disjoint))
    assert built.get_support_indices([[1, 0, 0]]).tolist() == [1]
    with pytest.raises(ValueError):
        ConvexHullHierarchy(TET[:3])
    with pytest.raises(ValueError):
        convex_hulls_intersect(TET, tangent, left_faces=FACES, right_faces=FACES[:, ::-1])
