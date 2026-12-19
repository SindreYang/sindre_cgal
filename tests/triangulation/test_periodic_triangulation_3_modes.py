"""集中回归中的三维普通与加权周期原生模式。"""

import numpy as np
import pytest

from sindre_cgal.periodic_triangulation import PeriodicDelaunay3, PeriodicRegular3


@pytest.mark.parametrize("weighted", (False, True))
def test_periodic_triangulation_3_native_enumeration_and_dual(weighted):
    p = np.asarray([[0.125, 0.25, 0.375]])
    tri = PeriodicRegular3(p, [0.001]) if weighted else PeriodicDelaunay3(p)
    assert tri.get_cover() == (27, False)
    for d in range(4):
        ids, off = tri.get_simplices(d)
        n = len(ids)
        assert n > 0 and ids.shape == (n, d + 1) and not ids.any()
        assert off.shape == (n, d + 1, 3)
        for mode, bound in (("stored", 27), ("unique_cover_domain", 1), ("stored_cover_domain", 27)):
            enum, offsets = tri.get_simplices(d, mode=mode)
            assert len(enum) >= n * bound
            assert offsets.shape == (len(enum), d + 1, 3)
            if mode == "stored":
                assert len(enum) == n * bound
    assert tri.is_valid()
    with pytest.raises(ValueError, match="not safely representable"):
        tri.set_cover(1)

    ids, offset = tri.get_simplices()
    xy = p[ids] + offset
    centers = tri.get_dual_points()
    lengths = np.linalg.norm(xy - centers[:, None], axis=2)
    assert np.allclose(lengths, lengths[:, :1])
    assert tri.get_dual_points(mode="unique_cover_domain").shape == (len(tri.get_simplices(mode="unique_cover_domain")[0]), 3)
    assert tri.get_dual_segments().shape == (len(tri.get_simplices(2)[0]), 2, 3)
    for d, callback in ((1, tri.get_dual_polygons), (0, tri.get_dual_cells)):
        edges, xyz = callback()
        assert len(edges) == len(tri.get_simplices(d)[0]) + 1
        assert edges[0] == 0 and edges[-1] == len(xyz)
        assert np.all(np.diff(edges) > 0)
        assert np.isfinite(xyz).all()


def test_periodic_delaunay_3_explicit_nonsparse_cover_conversion():
    p = np.asarray([(i / 5, j / 5, k / 5) for i in range(5) for j in range(5) for k in range(5)])
    tri = PeriodicDelaunay3(p)
    tri.set_cover(27)
    assert tri.get_cover() == (27, True)
    tri.set_cover(1)
    assert tri.get_cover() == (1, True)
    ids, _ = tri.get_simplices(0, mode="stored")
    assert sorted(ids.ravel()) == list(range(len(p)))


def test_periodic_delaunay_3_live_edits_periodic_distance_and_offsets():
    tri = PeriodicDelaunay3(np.empty((0, 3)))
    assert tri.locate([0, 0, 0])[0] == "empty"
    assert tri.get_nearest_vertex([0, 0, 0]) is None
    assert tri.insert([0.125, 0.5, 0.5]) == 0
    assert tri.insert([0.5, 0.5, 0.5]) == 1
    assert tri.get_nearest_vertex([0.995, 0.5, 0.5]) == 0
    tri.move(0, [0.1875, 0.75, 0.25])
    kind, (first, _), query_shift, (ids, off) = tri.locate([0.1875, 0.75, 0.25])
    assert kind == "vertex" and ids[0, first] == 0
    np.testing.assert_array_equal(query_shift, off[0, first])
    p = np.asarray([0.1875, 0.75, 0.25])
    ids, offsets = tri.get_simplices()
    row, k = np.argwhere(ids == 0)[0]
    assert tri.get_sphere_side(row, p, offset=offsets[row, k]) == 0
    assert tri.get_sphere_side(row, p, offset=offsets[row, k] + [6, 0, 0]) == -1
    assert tri.get_periodic_sphere_side(row, p) in (-1, 0, 1)
    tri.remove(1)
    assert tri.insert([0.5, 0.5, 0.5]) == 2
    assert set(tri.get_simplices()[0].ravel()) == {0, 2}


def test_periodic_regular_3_real_power_hidden_visibility_and_predicate():
    a = np.asarray([0.125, 0.25, 0.375])
    b = a + [1 / 256, 0, 0]
    w = 1 / 128
    tri = PeriodicRegular3([a], [w])
    assert tri.insert(b, 0.0) == 1
    assert tri.get_nearest_power_vertex(b) == 0  # 正则隐藏，并非普通距离 ID 1。
    assert list(tri.get_hidden_ids()) == [1]
    with pytest.raises(ValueError, match="hidden"):
        tri.remove(1)
    ids, off = tri.get_simplices()
    assert tri.get_power_sphere_side(0, a, weight=w, offset=off[0, 0]) == 0
    tri.remove(0)
    assert tri.get_hidden_ids().size == 0
    assert tri.get_nearest_power_vertex(b) == 1
    tri.move(1, [0.75, 0.25, 0.375])
    assert tri.get_nearest_power_vertex([0.75, 0.25, 0.375]) == 1
    assert tri.is_valid()
    with pytest.raises(ValueError, match="weight"):
        tri.insert(a, 0.015625)
