"""凸分解策略及有界近似解析圆边偏移。"""

import numpy as np
import pytest

from sindre_cgal.planar_polygons import minkowski_sum, polygon_point_relation
from sindre_cgal.rounded_offsets_2 import approximated_disk_offset


L = np.asarray([[0, 0], [4, 0], [4, 1], [1, 1], [1, 4], [0, 4]], dtype=float)
SQUARE = np.asarray([[0, 0], [1, 0], [1, 1], [0, 1]], dtype=float)


def _area(ring):
    x, y = ring.T
    return 0.5 * (x @ np.roll(y, -1) - y @ np.roll(x, -1))


@pytest.mark.parametrize("strategy", [
    "optimal", "hertel_mehlhorn", "greene", "angle_bisector", "vertical", "triangulation",
])
def test_decomposition_exact_l_shape_with_distinct_right_strategy(strategy):
    result = minkowski_sum([L], [SQUARE], method="decomposition",
                           decomposition=strategy, right_decomposition="nop")
    assert len(result) == 1
    assert sum(_area(ring) for ring in result[0]) == pytest.approx(16)
    assert polygon_point_relation(result, [[1, 4], [3, 3], [5, 1]]).tolist() == [1, -1, 0]


def test_convex_nop_is_native_and_rejects_concave_input():
    result = minkowski_sum([SQUARE], [SQUARE], method="decomposition", decomposition="nop")
    assert _area(result[0][0]) == pytest.approx(4)
    with pytest.raises(ValueError, match="convex"):
        minkowski_sum([L], [SQUARE], method="decomposition", decomposition="nop")


@pytest.mark.parametrize("strategy", ["vertical", "triangulation"])
def test_native_minkowski_decomposition_of_actual_holes(strategy):
    exterior = SQUARE * 8
    hole = SQUARE * 4 + [2, 2]
    result = minkowski_sum([exterior, hole], [SQUARE], method="decomposition",
                           decomposition=strategy, right_decomposition="nop")
    assert len(result) == 1 and len(result[0]) == 2
    assert sum(_area(r) for r in result[0]) == pytest.approx(72)
    with pytest.raises(ValueError, match="support holes"):
        minkowski_sum([exterior, hole], [SQUARE], method="decomposition", decomposition="greene")


def test_approximated_decomposition_disk_offset_preserves_analytic_curves():
    groups = approximated_disk_offset([L], 0.5, error_bound=0.02, method="convex_decomposition")
    assert len(groups) == 1 and len(groups[0]) == 1
    loop = groups[0][0]
    assert set(loop.kinds) == {0, 1}
    vertices = loop.curves[:, :2]
    np.testing.assert_allclose(vertices.min(axis=0), [-0.5, -0.5], atol=0.02)
    np.testing.assert_allclose(vertices.max(axis=0), [4.5, 4.5], atol=0.02)


@pytest.mark.parametrize("method", ["convolution", "convex_decomposition"])
def test_exact_disk_offset_methods_preserve_irrational_arc_vertices(method):
    from sindre_cgal.rounded_offsets_2 import exact_disk_offset

    # 旋转三角形的斜边产生需要根式构造的切点，不能用只测轴对齐代替。
    triangle = np.asarray([[0, 0], [4, 0], [2, 2]], dtype=float)
    out = exact_disk_offset([triangle], 0.5, method=method)
    assert len(out) == 1 and len(out[0]) == 1
    result = out[0][0]
    assert set(result.kinds) == {0, 1}
    arcs = result.curves[result.kinds != 0]
    assert np.all(arcs[:, -1] == 0.5)
    for endpoint in (arcs[:, :2], arcs[:, 2:4]):
        np.testing.assert_allclose(np.linalg.norm(endpoint - arcs[:, 4:6], axis=1), 0.5, atol=2e-14)
    assert any(abs(x - (4 + 0.5 / np.sqrt(2))) < 2e-14 for x in result.curves[:, 0])


def test_exact_inset_and_convex_decomposition_holes_guard():
    from sindre_cgal.rounded_offsets_2 import exact_disk_inset, exact_disk_offset

    result = exact_disk_inset(SQUARE * 4, 0.25)
    assert len(result) == 1 and len(result[0]) == 1
    loop = result[0][0]
    assert set(loop.kinds) == {0}
    np.testing.assert_allclose(np.sort(loop.curves[:, :2], axis=0), [[0.25, 0.25]] * 2 + [[3.75, 3.75]] * 2)
    assert exact_disk_inset(SQUARE, 1.0) == []
    with pytest.raises(ValueError, match="one simple"):
        exact_disk_offset([SQUARE * 8, SQUARE + [2, 2]], 0.5, method="convex_decomposition")
