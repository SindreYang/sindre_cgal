import numpy as np
import pytest

from sindre_cgal.parameterization import parameterize_disk


V = [[0., 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [.5, .5, .1]]
F = [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]


@pytest.mark.parametrize("method", ["mean_value", "tutte", "authalic", "conformal", "lscm", "arap"])
def test_uv_disk_preserves_rows_and_nonzero_face_orientation(method):
    uv = parameterize_disk((V, F), method=method)
    assert uv.shape == (5, 2) and np.isfinite(uv).all()
    tri = uv[F]
    a, b = (tri[:, 1] - tri[:, 0]), (tri[:, 2] - tri[:, 0])
    assert np.all(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0] > 0)


def test_uv_rejects_closed_surface():
    v = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
    f = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
    with pytest.raises(ValueError, match="disk"):
        parameterize_disk((v, f))


def test_uv_rejects_isolated_vertex():
    with pytest.raises(ValueError, match="isolated"):
        parameterize_disk((V + [[2, 2, 2]], F))


def _developable_strip(columns, rows, *, cylindrical):
    vertices = []
    faces = []
    for i in range(columns + 1):
        angle = 0 if i == columns else 2*np.pi*i/columns
        for j in range(rows + 1):
            if cylindrical:
                vertices.append((1.6*np.cos(angle), 1.6*np.sin(angle), 0.6*j))
            else:
                vertices.append((0.45*i, 0.6*j, 0.))
    for i in range(columns):
        for j in range(rows):
            a, b = i*(rows + 1) + j, (i + 1)*(rows + 1) + j
            faces.extend(((a, b, b+1), (a, b+1, a+1)))
    return np.asarray(vertices), np.asarray(faces)


def _assert_positive_uv(uv, faces):
    tri = uv[faces]
    a, b = (tri[:, 1] - tri[:, 0]), (tri[:, 2] - tri[:, 0])
    assert np.isfinite(uv).all()
    assert np.all(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0] > 0)


def _edge_length_ratios(vertices, faces, uv):
    with_repeats = faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    a, b = np.unique(np.sort(with_repeats, axis=1), axis=0).T
    return np.linalg.norm(uv[a]-uv[b], axis=1)/np.linalg.norm(vertices[a]-vertices[b], axis=1)


def test_arap_flat_disk_and_input_rows():
    v, f = _developable_strip(5, 4, cylindrical=False)
    permutation = np.random.default_rng(322).permutation(len(v))
    v, f = v[permutation], np.argsort(permutation)[f]
    v.setflags(write=False)
    f.setflags(write=False)
    uv = parameterize_disk((v, f), method="arap")
    assert uv.shape == (len(v), 2)
    _assert_positive_uv(uv, f)
    ratios = _edge_length_ratios(v, f, uv)
    np.testing.assert_allclose(ratios, 1, atol=1e-3, rtol=0)


def test_arap_seamed_cylinder_preserves_distinct_source_vertices():
    v, f = _developable_strip(10, 4, cylindrical=True)
    seam_left, seam_right = v[:5], v[-5:]
    np.testing.assert_array_equal(seam_left, seam_right)
    uv = parameterize_disk((v, f), method="arap")
    assert uv.shape == (len(v), 2)
    _assert_positive_uv(uv, f)
    # 3D 缝两侧对应点重合，二维展开后的间距应等于截面折线周长。
    perimeter = np.linalg.norm(np.diff(v[::5], axis=0), axis=1).sum()
    np.testing.assert_allclose(np.linalg.norm(uv[:5]-uv[-5:], axis=1), perimeter, atol=0.025, rtol=0)
    ratios = _edge_length_ratios(v, f, uv)
    np.testing.assert_allclose(ratios, 1, atol=5e-3, rtol=0)


def test_arap_rejects_numerically_unrepresentable_edge_or_area():
    v, f = _developable_strip(3, 3, cylindrical=False)
    for factor in (1e-170, 1e-90, 1e90, 1e170):
        with pytest.raises(ValueError, match="ARAP requires representable"):
            parameterize_disk((v*factor, f), method="arap")


@pytest.mark.parametrize(
    "arap_lambda, squared_edges",
    [(0, [0.156136044783, 0.296337073740, 0.365956339185, 0.215940008690]),
     (1, [0.853949023732, 1.63980506619, 1.97463771775, 1.18719524817]),
     (1000, [0.862412648432, 1.65729602693, 2.00040602704, 1.20334474178])],
)
def test_arap_lambda_matches_fixed_cgal_6_2_1_oracle(arap_lambda, squared_edges):
    """同一非平面夹具比对独立 C++ 默认求解器，排除 UV 整体镜像的影响。"""
    v = [(0., 0., 0.), (2., 0., 0.), (2., 1., 0.), (0., 1., 0.), (.8, .32, .38)]
    uv = parameterize_disk((v, F), method="arap", arap_lambda=arap_lambda)
    assert uv.shape == (5, 2)
    _assert_positive_uv(uv, F)
    np.testing.assert_allclose(np.sum((uv[:4] - uv[4])**2, axis=1), squared_edges, rtol=2e-5, atol=1e-8)


def test_arap_lambda_default_same_as_explicit_native_default():
    default = parameterize_disk((V, F), method="arap")
    explicit = parameterize_disk((V, F), method="arap", arap_lambda=1000.)
    np.testing.assert_allclose(default, explicit, rtol=0, atol=1e-12)


@pytest.mark.parametrize("value", [-1., np.nan, np.inf, -np.inf])
def test_arap_lambda_rejects_invalid_value(value):
    with pytest.raises(ValueError, match="arap_lambda"):
        parameterize_disk((V, F), method="arap", arap_lambda=value)


@pytest.mark.parametrize("method", ["mean_value", "tutte", "authalic", "conformal", "lscm"])
def test_arap_lambda_rejects_explicit_option_for_other_methods(method):
    with pytest.raises(ValueError, match="only available"):
        parameterize_disk((V, F), method=method, arap_lambda=1000.)


_ORBIFOLD_OCTAHEDRON = (
    np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=float),
    np.array([[p, a, b] for i in range(4) for p, a, b in ((4, i, (i + 1) % 4), (5, (i + 1) % 4, i))]),
)


@pytest.mark.parametrize("shape,cones", [
    ("square", [0, 1, 2]),
    ("diamond", [0, 1, 2]),
    ("triangle", [0, 1, 2]),
    ("parallelogram", [0, 1, 2, 3]),
])
@pytest.mark.parametrize("weights", ["cotangent", "mean_value"])
def test_orbifold_cut_sectors_tile_weight_and_readback(shape, cones, weights, capfd):
    from sindre_cgal.parameterization import get_orbifold_cone_mapping, parameterize_orbifold

    v, f = (array.copy() for array in _ORBIFOLD_OCTAHEDRON)
    uv, sectors, rows = parameterize_orbifold((v, f), cones, cones, shape=shape, weights=weights)
    mapped, reported = get_orbifold_cone_mapping((v, f), cones, cones)
    np.testing.assert_array_equal(v, _ORBIFOLD_OCTAHEDRON[0])
    np.testing.assert_array_equal(f, _ORBIFOLD_OCTAHEDRON[1])
    np.testing.assert_array_equal(sectors, mapped)
    np.testing.assert_array_equal(rows, reported)
    assert uv.shape == (len(f), 3, 2) and np.isfinite(uv).all()
    assert sectors.shape == f.shape and rows.shape == (2 * len(cones) - 2, 3)
    assert np.unique(sectors).size == len(v) + len(cones) - 2
    for i, vertex in enumerate(cones):
        copies = rows[rows[:, 0] == vertex]
        expected_role = 0 if i == 0 else (1 if i == len(cones) - 1 else 2)
        assert len(copies) == (2 if expected_role == 2 else 1)
        assert np.all(copies[:, 2] == expected_role)
        np.testing.assert_array_equal(copies[:, 1], np.unique(sectors[f == vertex]))
    delta = uv[:, 1:] - uv[:, :1]
    assert np.all(delta[:, 0, 0] * delta[:, 1, 1] - delta[:, 0, 1] * delta[:, 1, 0] > 0)
    capture = capfd.readouterr()
    assert not capture.out and not capture.err


def test_orbifold_rejects_invalid_or_closed_seams_without_upstream_output(capfd):
    from sindre_cgal.parameterization import get_orbifold_cone_mapping, parameterize_orbifold

    mesh = _ORBIFOLD_OCTAHEDRON
    with pytest.raises(ValueError, match="genus-zero"):
        get_orbifold_cone_mapping((V, F), [0, 1, 2], [0, 1, 2])
    with pytest.raises(ValueError, match="unique"):
        get_orbifold_cone_mapping(mesh, [0, 1, 2], [0, 1, 0, 2])
    with pytest.raises(ValueError, match="existing mesh edges"):
        get_orbifold_cone_mapping(mesh, [0, 2, 3], [0, 2, 3])
    with pytest.raises(ValueError, match="order"):
        get_orbifold_cone_mapping(mesh, [0, 2, 1, 3], [0, 1, 2, 3])
    with pytest.raises(ValueError, match="cone count"):
        parameterize_orbifold(mesh, [0, 1, 2], [0, 1, 2], shape="parallelogram")
    capture = capfd.readouterr()
    assert not capture.out and not capture.err
