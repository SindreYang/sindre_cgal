"""集中回归中的二维原生周期有状态模式。"""

import numpy as np
import pytest

from sindre_cgal.periodic_triangulation import PeriodicDelaunay2


def test_periodic_delaunay_2_native_simplex_enumerations():
    tri = PeriodicDelaunay2([[0.125, 0.25]])
    assert tri.get_cover() == (9, False)
    for dimension, count in enumerate((1, 3, 2)):
        ids, offsets = tri.get_simplices(dimension)
        assert ids.shape == (count, dimension + 1)
        assert not ids.any()
        assert offsets.shape == (count, dimension + 1, 2)
        assert len(tri.get_simplices(dimension, mode="stored")[0]) == count * 9
        for mode in ("unique_cover_domain", "stored_cover_domain"):
            a, b = tri.get_simplices(dimension, mode=mode)
            assert len(a) >= (count if mode == "unique_cover_domain" else count * 9)
            assert b.shape == (len(a), dimension + 1, 2)
    with pytest.raises(ValueError, match="not representable"):
        tri.set_cover(1)


def test_periodic_delaunay_2_changes_cover_without_changing_ids():
    xy = np.asarray([(i / 8, j / 8) for i in range(8) for j in range(8)])
    tri = PeriodicDelaunay2(xy)
    tri.set_cover(9)
    assert tri.get_cover() == (9, True)
    assert len(tri.get_simplices(mode="stored")[0]) == len(xy) * 2 * 9
    tri.set_cover(1)
    assert tri.get_cover() == (1, True)
    assert len(tri.get_simplices(mode="stored")[0]) == len(xy) * 2
    assert set(tri.get_simplices()[0].ravel()) == set(range(len(xy)))


def test_periodic_delaunay_2_live_edit_stable_input_identity():
    tri = PeriodicDelaunay2(np.empty((0, 2)))
    assert tri.locate([0, 0])[0] == "empty"
    assert tri.get_nearest_vertex([0, 0]) is None
    assert tri.insert([0.125, 0.5]) == 0
    assert tri.insert([0.5, 0.5]) == 1
    assert tri.get_nearest_vertex([0.99, 0.5]) == 0
    tri.move(0, [0.25, 0.25])
    assert tri.get_nearest_vertex([0.25, 0.25]) == 0
    assert tri.locate([0.25, 0.25])[0] == "vertex"
    with pytest.raises(ValueError, match="Duplicate"):
        tri.move(0, [0.5, 0.5])
    tri.remove(1)
    with pytest.raises(ValueError, match="Unknown"):
        tri.remove(1)
    assert tri.insert([0.5, 0.5]) == 2
    assert set(tri.get_simplices(0)[0].ravel()) == {0, 2}


def test_periodic_delaunay_2_predicates_on_actual_copy_and_dual():
    # 有二进制精确坐标；周期副本不能当作与基本点共享同一个嵌入点。
    sites = np.asarray([(i / 4 + 2, j / 4 - 1) for i in range(4) for j in range(4)])
    tri = PeriodicDelaunay2(sites, origin=[2, -1])
    ids, offsets = tri.get_simplices()
    for i, (row, shifts) in enumerate(zip(ids, offsets)):
        verts = sites[row] + shifts
        assert tri.get_face_side(i, sites[row[0]], offset=shifts[0]) == 0
        assert tri.get_circumcircle_side(i, sites[row[0]], offset=shifts[0]) == 0
        assert tri.get_face_side(i, verts.mean(axis=0) - np.floor(verts.mean(axis=0) - [2,-1]),
                                 offset=np.floor(verts.mean(axis=0) - [2,-1]).astype(int)) == 1
        assert tri.get_face_side(i, sites[row[0]], offset=shifts[0]+[6,0]) == -1
    dual = tri.get_dual_points()
    radius = np.linalg.norm(sites[ids] + offsets - dual[:, None], axis=2)
    assert np.allclose(radius, radius[:, :1])
    assert tri.get_dual_segments().shape == (len(tri.get_simplices(1)[0]), 2, 2)


def test_periodic_delaunay_2_native_conflict_and_boundary():
    tri = PeriodicDelaunay2([[0.125, 0.125], [0.5, 0.25], [0.875, 0.75], [0.5, 0.875]])
    faces, edges = tri.get_conflicts([0.375, 0.625])
    assert len(faces[0]) > 0 and len(edges[0]) > 0
    assert faces[1].shape == (len(faces[0]), 3, 2)
    assert edges[1].shape == (len(edges[0]), 2, 2)
    assert all(len(item[0]) == 0 for item in tri.get_conflicts([0.125, 0.125]))


def test_periodic_nearest_uses_both_periodic_copies_and_exact_tie_break():
    t = PeriodicDelaunay2([[10.25, -3.75], [11.75, -2.25]], origin=[10, -4], period=2)
    assert t.get_nearest_vertex([10, -4]) == 0
    assert t.get_nearest_vertex([np.nextafter(10., 12.), -4]) == 0
    assert t.get_nearest_vertex([np.nextafter(12., 10.), -4]) == 1
    assert t.get_nearest_vertex([10, np.nextafter(-2., -4.)]) == 1
    t.remove(0)
    assert t.get_nearest_vertex([10, -4]) == 1
    assert t.get_nearest_vertex([11.75, -2.25]) == 1
