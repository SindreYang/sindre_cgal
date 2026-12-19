"""对比固定 CGAL 6.2.1 原生有序边界引导补面。"""

import numpy as np
import pytest

from sindre_cgal.mesh_hole_filling import triangulate_hole_polyline


def test_guides_change_nonplanar_patch_diagonal():
    boundary = np.array([[0, 0, 0], [2, 0, 0], [2, 2, 0.5], [0, 2, 0]])
    guides = np.array([[1, -1, -3], [3, 1, -3], [1, 3, -3], [-1, 1, -3]])
    plain = triangulate_hole_polyline(boundary, prefer_planar=False)
    guided = triangulate_hole_polyline(boundary, prefer_planar=False, third_points=guides)
    # CGAL 6.2.1 的独立原生同输入结果：不引导时选 1–3，引导时选 0–2。
    assert {tuple(sorted(face)) for face in plain} == {(0, 1, 3), (1, 2, 3)}
    assert {tuple(sorted(face)) for face in guided} == {(0, 1, 2), (0, 2, 3)}
    directed = {(a, b) for face in guided for a, b in zip(face, np.roll(face, -1))}
    assert {(0, 1), (1, 2), (2, 3), (3, 0)} <= directed
    closed = np.vstack((boundary, boundary[0]))
    np.testing.assert_array_equal(
        triangulate_hole_polyline(closed, prefer_planar=False, third_points=guides), guided
    )
    with pytest.raises(ValueError, match="prefer_planar=False"):
        triangulate_hole_polyline(boundary, third_points=guides)
    with pytest.raises(ValueError, match="one finite third point per cyclic edge"):
        triangulate_hole_polyline(
            closed, prefer_planar=False, third_points=np.vstack((guides, guides[0]))
        )
    collinear = guides.copy()
    collinear[-1] = [0, 1, 0]
    with pytest.raises(ValueError, match="degenerate incident face"):
        triangulate_hole_polyline(boundary, prefer_planar=False, third_points=collinear)
    nonfinite = guides.astype(float)
    nonfinite[0, 2] = np.nan
    with pytest.raises(ValueError, match="one finite third point per cyclic edge"):
        triangulate_hole_polyline(boundary, prefer_planar=False, third_points=nonfinite)
