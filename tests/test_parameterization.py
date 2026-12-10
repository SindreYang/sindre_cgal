import numpy as np
import pytest

from compas_cgal.parameterization import parameterize_disk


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
