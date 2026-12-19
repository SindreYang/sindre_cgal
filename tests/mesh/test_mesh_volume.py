"""封闭壳体的 CGAL 原生体域判定回归。"""
import numpy as np
import pytest

from sindre_cgal.repair import has_volume_boundary


_TETRA_VERTICES = np.array([[-1, -1, -1], [3, -1, -1], [-1, 3, -1], [-1, -1, 3]])
_TETRA_FACES = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])


def _two_shells(scale, offset, inward):
    """返回两个四面体的数组；只翻转第二个壳体。"""
    inner_faces = _TETRA_FACES[:, ::-1] if inward else _TETRA_FACES
    return (
        np.concatenate([_TETRA_VERTICES, _TETRA_VERTICES * scale + offset]),
        np.concatenate([_TETRA_FACES, inner_faces + 4]),
    )


@pytest.mark.parametrize(
    "scale,offset,inward,expected",
    [
        (0.25, 0, True, True),
        (0.25, 0, False, False),
        (1.0, 8, False, True),
        (1.0, 8, True, False),
    ],
    ids=["oriented-cavity", "wrong-cavity-winding", "separate-solids", "mixed-top-level"],
)
def test_nested_and_disjoint_shells(scale, offset, inward, expected):
    v, f = _two_shells(scale, offset, inward)
    v_before, f_before = v.copy(), f.copy()
    assert has_volume_boundary(v, f) is expected
    np.testing.assert_array_equal(v, v_before)
    np.testing.assert_array_equal(f, f_before)


def test_inward_shell_bounds_unbounded_volume():
    # 有效的 CGAL 体域可以无界；不能当作“有界正实体”谓词。
    assert has_volume_boundary(_TETRA_VERTICES, _TETRA_FACES[:, ::-1])


def test_nested_island_bounds_volume():
    v, f = _two_shells(0.5, 0, True)
    v = np.concatenate([v, _TETRA_VERTICES * 0.25])
    f = np.concatenate([f, _TETRA_FACES + 8])
    assert has_volume_boundary(v, f)


def test_crossing_shells_are_rejected():
    v, f = _two_shells(1, [1, 1, 0], False)
    with pytest.raises(ValueError, match="self-intersections"):
        has_volume_boundary(v, f)


def test_open_and_empty_mesh_are_rejected():
    for f in (_TETRA_FACES[:-1], _TETRA_FACES[:0]):
        with pytest.raises(ValueError, match="nonempty closed"):
            has_volume_boundary(_TETRA_VERTICES, f)


def test_isolated_vertex_is_rejected():
    v = np.concatenate([_TETRA_VERTICES, [[20.0, 0.0, 0.0]]])
    with pytest.raises(ValueError, match="isolated"):
        has_volume_boundary(v, _TETRA_FACES)


def test_pinched_vertex_is_rejected():
    # 两闭壳只共享同一个角点，结构上不是流形。
    v = np.concatenate([_TETRA_VERTICES, -_TETRA_VERTICES[1:] - 2])
    lookup = np.array([0, 4, 5, 6])
    f = np.concatenate([_TETRA_FACES, lookup[_TETRA_FACES[:, ::-1]]])
    with pytest.raises(ValueError, match="manifold|Invalid mesh topology"):
        has_volume_boundary(v, f)


def test_degenerate_face_is_rejected():
    v = _TETRA_VERTICES.copy()
    v[1] = v[0]
    with pytest.raises(ValueError, match="Degenerate"):
        has_volume_boundary(v, _TETRA_FACES)


@pytest.mark.parametrize(
    "f", [_TETRA_FACES.astype(float), _TETRA_FACES - 1, _TETRA_FACES + 2]
)
def test_input_indices_are_checked(f):
    with pytest.raises(ValueError):
        has_volume_boundary(_TETRA_VERTICES, f)


def test_nonfinite_vertices_are_rejected():
    v = _TETRA_VERTICES.astype(float)
    v[0, 0] = np.inf
    with pytest.raises(ValueError, match="finite"):
        has_volume_boundary(v, _TETRA_FACES)
