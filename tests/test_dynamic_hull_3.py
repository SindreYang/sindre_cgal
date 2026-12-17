from collections import Counter

import numpy as np
import pytest

from sindre_cgal.dynamic_hull_3 import DelaunayHull3


def test_dynamic_delaunay_hull_removes_and_adds_real_native_faces():
    hull = DelaunayHull3([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    assert hull.get_dimension() == 2
    assert hull.get_faces().shape == (0, 3)
    assert hull.insert([[0, 0, 1]]).tolist() == [3]
    assert hull.get_dimension() == 3
    assert hull.get_faces().shape == (4, 3)
    with pytest.raises(ValueError):
        hull.insert([[0, 0, 2], [0, 0, 0]])
    assert hull.get_sites()[0].tolist() == [0, 1, 2, 3]
    assert hull.insert([[0, 0, 2]]).tolist() == [4]
    # CGAL 导出的是 Delaunay 边界面图，不是只包含极点的压缩凸包：
    # 旧顶点 3 严格处于新边 (0,4) 的相对内部，原生表面须保留拆边。
    assert hull.insert([[0.125, 0.125, 0.25]]).tolist() == [5]
    faces = hull.get_faces()
    assert set(faces.ravel()) == {0, 1, 2, 3, 4}
    edges = Counter(tuple(sorted((face[i], face[(i + 1) % 3]))) for face in faces for i in range(3))
    assert edges[0, 3] == edges[3, 4] == 2 and (0, 4) not in edges
    assert set(edges.values()) == {2}
    sites = dict(zip(*hull.get_sites()))
    a, b, c = np.asarray([[sites[i] for i in face] for face in faces]).transpose(1, 0, 2)
    normals = np.cross(b - a, c - a)
    assert np.all(np.einsum("ij,ij->i", normals, sites[5] - a) < 0)
    # 解析体积是 (1*1*2)/6；导出保留拆边且没有多算一片面。
    assert np.einsum("ij,ij->", a, np.cross(b, c)) == 2
    hull.remove([5, 4])
    assert set(hull.get_faces().ravel()) == {0, 1, 2, 3}
    hull.remove([3])
    assert hull.get_dimension() == 2 and hull.get_faces().shape == (0, 3)
    assert hull.insert([[0, 0, 1]]).tolist() == [6]
    with pytest.raises(ValueError):
        hull.remove([1, 3])
    assert hull.get_sites()[0].tolist() == [0, 1, 2, 6]
    ids, points = hull.get_sites()
    by_id = dict(zip(ids, points))
    for face in hull.get_faces():
        a, b, c = [by_id[i] for i in face]
        opposite, = set(ids) - set(face)
        assert np.dot(np.cross(b - a, c - a), by_id[opposite] - a) < 0
