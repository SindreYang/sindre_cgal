"""固定与自由边界、保留孔洞、虚拟切缝及外部 UV 诊断回归。"""

import numpy as np
import pytest

from sindre_cgal.parameterization import is_uv_injective
from sindre_cgal.parameterization import parameterize_disk
from sindre_cgal.parameterization import parameterize_holed_surface
from sindre_cgal.parameterization import parameterize_virtual_seams
from sindre_cgal.parameterization import postprocess_uv_mvc


def _fan():
    v = np.array([[0, 0, 0], [.35, 0, 0], [2, 0, 0], [2, .6, 0], [2, 1.5, 0],
                  [1.3, 1.5, 0], [0, 1.5, 0], [0, .55, 0], [.8, .6, .1]])
    return v, np.array([[i, (i + 1) % 8, 8] for i in range(8)])


def _quad():
    return np.array([[0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0], [.8, .32, .38]]), np.array([[i, (i + 1) % 4, 4] for i in range(4)])


def _annulus():
    theta = np.arange(8) * np.pi / 4
    r = np.column_stack((np.cos(theta), np.sin(theta), np.zeros_like(theta)))
    triangles = []
    for i in range(8):
        j = (i + 1) % 8
        triangles.extend(([i, j, j + 8], [i, j + 8, i + 8]))
    return np.vstack((r * 2., r)), np.asarray(triangles)


def _octahedron():
    v = np.array([[1., 0, 0], [0, 1., 0], [-1., 0, 0], [0, -1., 0], [0, 0, 1.], [0, 0, -1.]])
    f = np.array([[p, a, b] for i in range(4) for p, a, b in ((4, i, (i + 1) % 4), (5, (i + 1) % 4, i))])
    return v, f


def _signed_uv(triangles):
    delta = triangles[:, 1:] - triangles[:, :1]
    return delta[:, 0, 0] * delta[:, 1, 1] - delta[:, 0, 1] * delta[:, 1, 0]


@pytest.mark.parametrize("method", ["mean_value", "tutte", "authalic", "conformal"])
def test_native_circle_uniform_spacing_is_distinct_from_arc_length(method):
    mesh = _fan()
    uv_uniform = parameterize_disk(mesh, method=method, boundary="circle_uniform")
    uv_length = parameterize_disk(mesh, method=method)

    def lengths(uv):
        return np.linalg.norm(np.roll(uv[:8], 1, axis=0) - uv[:8], axis=1)

    assert np.ptp(lengths(uv_uniform)) < 1e-12
    assert np.ptp(lengths(uv_length)) > .03
    assert is_uv_injective(mesh, uv_uniform)


@pytest.mark.parametrize("mode", ["square_uniform", "square_arc_length"])
def test_native_auto_square_boundary_has_unit_square_corners(mode):
    mesh = _fan()
    uv = parameterize_disk(mesh, method="tutte", boundary=mode)
    sig = np.ptp(uv[:8], axis=0)
    np.testing.assert_allclose(sig, [1, 1], atol=1e-12)
    assert is_uv_injective(mesh, uv)
    assert np.all(_signed_uv(uv[mesh[1]]) > 0)


def test_native_explicit_square_corners_and_length_ratios():
    mesh = _fan()
    chosen = [0, 2, 4, 6]
    uniform = parameterize_disk(mesh, boundary="square_uniform", corners=chosen)
    length = parameterize_disk(mesh, boundary="square_arc_length", corners=chosen)
    np.testing.assert_allclose(uniform[0], [0, 0], atol=1e-12)
    np.testing.assert_allclose(length[0], [0, 0], atol=1e-12)
    np.testing.assert_allclose(np.linalg.norm(uniform[1] - uniform[0]), 0.5, atol=1e-12)
    np.testing.assert_allclose(np.linalg.norm(length[1] - length[0]), 0.35 / 2, atol=1e-12)


@pytest.mark.parametrize("kwargs,message", [
    ({"boundary": "circle_uniform", "corners": [0, 2, 4, 6]}, "square boundary"),
    ({"boundary": "square_uniform", "corners": [0, 4, 2, 6]}, "cyclic order"),
    ({"boundary": "square_uniform", "corners": [0, 2, 4, 8]}, "selected boundary"),
    ({"boundary": "square_uniform", "corners": [0, 2, 2, 6]}, "distinct"),
])
def test_square_corner_input_validated_before_native_call(kwargs, message):
    with pytest.raises(ValueError, match=message):
        parameterize_disk(_fan(), **kwargs)


def test_lscm_explicit_anchor_rows_preserve_position_after_orientation():
    mesh = _quad()
    uv = parameterize_disk(mesh, method="lscm", anchors=[1, 3])
    np.testing.assert_allclose(uv[[1, 3]], [[0, .5], [1, .5]], atol=2e-12)
    assert np.all(_signed_uv(uv[mesh[1]]) > 0)
    assert is_uv_injective(mesh, uv)


def test_arap_lambda_zero_native_selected_anchor_location():
    mesh = _quad()
    anchors = [0, 2]
    initial = parameterize_disk(mesh, method="mean_value")
    mapped = parameterize_disk(mesh, method="arap", arap_lambda=0, anchors=anchors)
    edge = np.linalg.norm(mapped[anchors[0]] - mapped[anchors[1]])
    assert edge == pytest.approx(np.linalg.norm(initial[anchors[0]]-initial[anchors[1]]), abs=1e-12)
    assert is_uv_injective(mesh, mapped)
    with pytest.raises(ValueError, match="anchors require"):
        parameterize_disk(mesh, method="arap", arap_lambda=1, anchors=anchors)


def test_arap_controls_change_original_geometry_nonrigidly():
    mesh = _quad()
    one = parameterize_disk(mesh, method="arap", arap_lambda=1, arap_iterations=1, arap_tolerance=0)
    several = parameterize_disk(mesh, method="arap", arap_lambda=1, arap_iterations=12, arap_tolerance=0)
    loose = parameterize_disk(mesh, method="arap", arap_lambda=1, arap_iterations=12, arap_tolerance=1e8)

    def signature(uv):
        return np.linalg.norm(uv[:4] - uv[4], axis=1)

    assert all(is_uv_injective(mesh, uv) for uv in (one, several, loose))
    assert np.linalg.norm(signature(one) - signature(several)) > 1e-5
    np.testing.assert_allclose(signature(loose), signature(one), atol=1e-10, rtol=1e-10)


@pytest.mark.parametrize("key,value", [("arap_iterations", 0), ("arap_iterations", 1.5), ("arap_iterations", True),
                                         ("arap_tolerance", np.inf), ("arap_tolerance", -1.)])
def test_arap_iterations_and_tolerance_guard_before_solving(key, value):
    with pytest.raises(ValueError, match=key):
        parameterize_disk(_quad(), method="arap", **{key: value})


def test_holed_mesh_remains_original_and_explicit_outer_rim_mapped():
    mesh = _annulus()
    v, f = mesh
    old = v.copy(), f.copy()
    with pytest.raises(ValueError, match="connected disk"):
        parameterize_disk(mesh, method="tutte")
    uv = parameterize_holed_surface(mesh, [0, 1])
    assert uv.shape == (len(v), 2)
    assert np.all(_signed_uv(uv[f]) > 0)
    center = uv[:8].mean(axis=0)
    np.testing.assert_allclose(np.linalg.norm(uv[:8] - center, axis=1), 0.5, atol=1e-11)
    assert np.all(np.linalg.norm(uv[8:] - center, axis=1) < 0.49)
    np.testing.assert_array_equal(v, old[0])
    np.testing.assert_array_equal(f, old[1])


def test_holed_mesh_open_boundary_selector_required():
    with pytest.raises(ValueError, match="existing boundary edge"):
        parameterize_holed_surface(_annulus(), [0, 8])
    with pytest.raises(ValueError, match="one or more holes"):
        parameterize_holed_surface(_quad(), [0, 1])


def test_virtual_seams_return_distinct_uv_for_one_3d_vertex():
    mesh = _octahedron()
    _, f = mesh
    uv = parameterize_virtual_seams(mesh, [[0, 1], [1, 2]])
    assert uv.shape == (len(f), 3, 2)
    assert np.all(_signed_uv(uv) > 0)
    assert np.unique(uv[f == 1], axis=0).shape[0] == 2
    assert np.unique(uv[f == 0], axis=0).shape[0] == 1


@pytest.mark.parametrize("edges", [[[0, 1]], [[0, 2], [1, 2]], [[0, 1], [1, 0]]])
def test_wrong_seam_topology_or_edges_never_succeed(edges):
    with pytest.raises(ValueError, match="seam|Seam"):
        parameterize_virtual_seams(_octahedron(), edges)


def test_external_uv_injectivity_includes_nonlocal_overlap():
    mesh = _fan()
    t = np.arange(8)*np.pi/2
    points = np.vstack((np.column_stack((np.cos(t), np.sin(t))), [0, 0]))
    assert np.all(_signed_uv(points[mesh[1]]) > 0)  # 两重覆盖但无局部反面。
    assert not is_uv_injective(mesh, points)
    good = parameterize_disk(mesh)
    assert is_uv_injective(mesh, good)
    assert is_uv_injective(mesh, good * [1, -1])
    good[1] = good[0]
    assert not is_uv_injective(mesh, good)


def test_mvc_postprocess_repairs_external_fold_without_changing_input():
    mesh = _quad()
    folded = np.array([[0., 0], [1, 0], [1, 1], [0, 1], [1.2, .45]])
    old = folded.copy()
    assert not is_uv_injective(mesh, folded)
    repaired = postprocess_uv_mvc(mesh, folded)
    assert is_uv_injective(mesh, repaired)
    np.testing.assert_allclose(repaired[:4], old[:4], atol=1e-12)
    np.testing.assert_array_equal(folded, old)


def test_mvc_rejects_nonsimple_boundary_or_undefined_vertices():
    mesh = _quad()
    bad = [[0, 0], [1, 1], [1, 0], [0, 1], [.2, .3]]
    with pytest.raises(ValueError, match="simple UV boundary"):
        postprocess_uv_mvc(mesh, bad)
    with pytest.raises(ValueError, match="finite"):
        is_uv_injective(mesh, np.full((5, 2), np.nan))
