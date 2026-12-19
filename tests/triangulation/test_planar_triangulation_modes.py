"""二维剖分的原生定位、功率几何及共享 CDT 层级。"""
import numpy as np
import pytest

from sindre_cgal.triangulation import (
    PlanarDelaunay2,
    RegularTriangulation2,
    get_cdt_constraint_hierarchy,
)


def test_native_location_in_dimension_two_and_one():
    d = PlanarDelaunay2([[0, 0], [2, 0], [0, 2]])
    kinds = d.locate([[0, 0], [1, 0], [.25, .25], [4, 4]])
    assert kinds[:, 0].tolist() == [0, 1, 2, 3]
    assert kinds[0].tolist() == [0, 0, -1, -1]
    assert set(kinds[1, 1:3]) == {0, 1}
    assert set(kinds[2, 1:]) == {0, 1, 2}
    one = PlanarDelaunay2([[0, 0], [2, 0]])
    assert one.locate([[1, 0], [3, 0], [1, 1]])[:, 0].tolist() == [1, 3, 4]
    assert PlanarDelaunay2(np.zeros((0, 2))).locate([[0, 0]])[0, 0] == 4
    with pytest.raises(ValueError, match="Duplicate"):
        PlanarDelaunay2([[0, 0], [0, 0]])


def test_exact_regular_triangulation_keeps_hidden_input_and_signed_power():
    points = [[0, 0], [3, 0], [0, 3], [.8, .8], [0, 0]]
    weights = [0., 0., 0., -100., -2.]
    r = RegularTriangulation2(points, weights)
    faces, visible = r.get_geometry()
    assert len(faces) == 1
    assert visible.tolist() == [0, 1, 2]
    assert r.get_hidden_sites().tolist() == [3, 4]
    ids, power = r.get_nearest_power_sites([[.1, 0], [3, 0]])
    assert ids.tolist() == [0, 1]
    np.testing.assert_allclose(power, [.01, 0.])
    one = RegularTriangulation2([[5, 5]], [4.])
    assert one.get_nearest_power_sites([[5, 5]])[1].tolist() == [-4.]
    with pytest.raises(ValueError, match="Duplicate weighted"):
        RegularTriangulation2([[0, 0], [0, 0]], [1, 1])


def test_cdt_subconstraints_retain_ordinary_overlaps_and_original_direction():
    box = [[0, 0], [4, 0], [4, 4], [0, 4]]
    ca = [[0, 2], [4, 2]]
    cb = [[3, 2], [1, 2]]
    cc = [[2, 0], [2, 4]]
    h = get_cdt_constraint_hierarchy(box, curves=[ca, cb, cc])
    chains = [h.vertices[h.source_vertices[a:b]].tolist()
              for a, b in zip(h.source_offsets[:-1], h.source_offsets[1:])]
    assert chains[0][0] == chains[0][-1]
    assert chains[1] == [[0, 2], [1, 2], [2, 2], [3, 2], [4, 2]]
    assert chains[2] == [[3, 2], [2, 2], [1, 2]]
    assert chains[3] == [[2, 0], [2, 2], [2, 4]]
    multi = []
    for edge, start, end in zip(h.subedges, h.context_offsets[:-1], h.context_offsets[1:]):
        if set(h.contexts[start:end, 0]) == {1, 2}:
            u, v = h.vertices[edge]
            directions = dict(h.contexts[start:end])
            assert directions[1] == (1 if u[0] < v[0] else -1)
            assert directions[2] == -directions[1]
            multi.append(edge)
    assert len(multi) == 2
