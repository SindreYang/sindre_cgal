"""按原生二维拓扑验证假设插点与保留无界边的功率图。"""

import numpy as np
import pytest

from sindre_cgal.triangulation import PlanarDelaunay2, RegularTriangulation2


def test_planar_delaunay_conflicts_keep_infinite_faces_and_do_not_mutate():
    points = [[0, 0], [4, 0], [0, 4]]
    tri = PlanarDelaunay2(points)
    before = tri.locate([[1, 1]])
    assert set(tri.get_conflicts([1, 1]).faces[0]) == {0, 1, 2}
    exterior = tri.get_conflicts([5, 1])
    assert len(exterior.faces) > 0 and -1 in exterior.faces
    assert exterior.boundary.shape[1] == 2
    assert len(tri.get_conflicts([0, 0]).faces) == 0
    np.testing.assert_array_equal(tri.locate([[1, 1]]), before)
    with pytest.raises(ValueError, match="dimension 2"):
        PlanarDelaunay2([[0, 0], [1, 0]]).get_conflicts([0.5, 0.1])


def test_regular_conflicts_and_predicted_hidden_site_do_not_mutate():
    p = [[0, 0], [4, 0], [4, 4], [0, 4], [2, 2]]
    tri = RegularTriangulation2(p, [0] * 5)
    before = tri.get_geometry()
    new = tri.get_conflicts([2, 2], weight=4)
    assert len(new.faces) > 0 and len(new.boundary) > 0
    assert list(new.hidden_vertices) == [4]
    assert tri.get_conflicts([2, 2], weight=-4).faces.size == 0
    assert tri.get_conflicts([2, 2], weight=0).faces.size == 0
    for old, current in zip(before, tri.get_geometry()):
        np.testing.assert_array_equal(old, current)


def test_exact_power_diagram_centers_segments_rays_and_radical_line():
    points = np.asarray([[0, 0], [3, 0], [0, 4], [4, 5]], dtype=float)
    weights = np.asarray([0.0, 3.0, 4.0, 1.0])
    result = RegularTriangulation2(points, weights).get_power_dual()
    assert set(result.edge_kinds) == {0, 1}
    power = np.sum((points[result.face_sites] - result.vertices[:, None]) ** 2, axis=2) - weights[result.face_sites]
    np.testing.assert_allclose(power - power[:, :1], 0, atol=1e-12)
    for kinds, geom, ids in zip(result.edge_kinds, result.edge_geometry, result.edge_sites):
        a, b = geom.reshape(2, 2)
        if kinds == 1:
            b = a + b
        for point in (a, b):
            distances = np.sum((points[ids] - point) ** 2, axis=1) - weights[ids]
            assert distances[0] == pytest.approx(distances[1])

    line = RegularTriangulation2([[0, 0], [4, 0]], [0, 8]).get_power_dual()
    assert line.vertices.shape == (0, 2)
    assert list(line.edge_kinds) == [2]
    assert line.edge_geometry[0, 0] == pytest.approx(1)
    assert line.edge_geometry[0, 2] == pytest.approx(0)
