"""原生 Skin Surface / 球并集，验证网格、细分和异常输入。"""
from collections import Counter
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.skin_surface import generate_skin_surface


def _check(v, f, components, expected_components):
    assert v.shape[1] == f.shape[1] == 3
    assert v.dtype == np.float64 and f.dtype == np.int32
    assert np.isfinite(v).all() and np.unique(f).tolist() == list(range(len(v)))
    assert components.dtype == np.int32 and components.shape == (len(f),)
    assert np.unique(components).tolist() == list(range(expected_components))
    for c in range(expected_components):
        faces = f[components == c]
        edges = Counter(tuple(sorted(e)) for t in faces for e in combinations(t,2))
        assert set(edges.values()) == {2}
        assert len(set(faces.flatten())) - len(edges) + len(faces) == 2
        q = v[faces]
        volumes6 = np.einsum("ni,ni->n", q[:,0], np.cross(q[:,1],q[:,2]))
        assert volumes6.sum() > 0
        assert np.all(np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1) > 0)


@pytest.mark.parametrize("shrink", [.25, .5, .85, 1.])
def test_single_ball_has_expected_radius(shrink):
    center = np.array([[1.5,2.,-1.]])
    weights = np.array([1.44])
    result = generate_skin_surface(center, weights, shrink_factor=shrink, subdivisions=1)
    _check(*result, 1)
    radius = np.linalg.norm(result[0] - center, axis=1)
    np.testing.assert_allclose(radius, 1.2, atol=2e-6, rtol=1e-3)
    np.testing.assert_array_equal(weights, [1.44])
    np.testing.assert_array_equal(center, [[1.5,2.,-1.]])


def test_grow_balls_switch_controls_actual_shrink():
    c = np.array([[0.,0.,0.]])
    out = generate_skin_surface(c, [4], shrink_factor=.25, grow_balls=False, subdivisions=1)
    _check(*out, 1)
    np.testing.assert_allclose(np.linalg.norm(out[0], axis=1), 1., atol=2e-6, rtol=1e-3)


def test_disconnected_balls_preserve_two_shells():
    c = np.array([[0.,0.,0.],[4.,2.,1.]])
    out = generate_skin_surface(c, [1., .25], shrink_factor=.62)
    _check(*out, 2)
    centers_by_shell = [out[0][np.unique(out[1][out[2] == k])].mean(axis=0) for k in range(2)]
    assert np.all(np.min(np.linalg.norm(np.asarray(centers_by_shell)[:,None]-c, axis=2), axis=1)<.25)


def test_original_cgal_tetrahedral_example_refines_without_cracks():
    centers = [[1,-1,-1],[1,1,1],[-1,1,-1],[-1,-1,1]]
    weights = [1.25] * 4
    a = generate_skin_surface(centers, weights, shrink_factor=.5)
    b = generate_skin_surface(centers, weights, shrink_factor=.5, subdivisions=2)
    assert a[1].shape[0] * 16 == b[1].shape[0]
    assert np.unique(a[2]).size == np.unique(b[2]).size
    assert all(np.isfinite(m).all() for m in b)


def test_weighted_ball_packed_under_unequal_radii():
    centers = [[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]]
    weights = [2, 1, 1]
    skin = generate_skin_surface(centers,weights,shrink_factor=.5)
    endpoint = generate_skin_surface(centers,weights,shrink_factor=1.)
    _check(*skin, 1)
    _check(*endpoint, 1)
    assert skin[0].shape != endpoint[0].shape or not np.allclose(skin[0], endpoint[0])


def test_budget_applied_before_subdivision():
    c = [[0.,0.,0.]]
    size = len(generate_skin_surface(c,[1])[1])
    with pytest.raises(RuntimeError, match="base level"):
        generate_skin_surface(c,[1],max_faces=size-1)
    with pytest.raises(RuntimeError, match="subdivision would exceed"):
        generate_skin_surface(c,[1],subdivisions=2,max_faces=4*size)


@pytest.mark.parametrize("c,w,msg", [
    ([],[],"Expected"),
    (np.empty((0,3)),[],"nonempty"),
    ([[0,0]],[1],"Expected"),
    ([[0,0,0]],[[1]],"Expected"),
    ([[0,0,0]],[0],"positive"),
    ([[0,0,0]],[-1],"positive"),
    ([[0,1,np.nan]],[1],"finite"),
    ([[0,0,0]],[np.inf],"finite"),
    ([[0,0,0],[1e100,0,0]], [1e-290,1], "representable"),
])
def test_invalid_ball_data(c,w,msg):
    with pytest.raises(ValueError, match=msg):
        generate_skin_surface(c,w)


@pytest.mark.parametrize("kwargs,match", [
    ({"shrink_factor":0},"shrink_factor"),
    ({"shrink_factor":np.nan},"shrink_factor"),
    ({"shrink_factor":1.1},"shrink_factor"),
    ({"subdivisions":-1},"subdivision"),
    ({"subdivisions":9},"subdivision"),
    ({"max_faces":1},"budget"),
])
def test_invalid_parameters(kwargs,match):
    with pytest.raises(ValueError, match=match):
        generate_skin_surface([[0,0,0]],[1],**kwargs)


def test_unrepresentable_translated_mesh_is_rejected():
    with pytest.raises(RuntimeError, match="Invalid Skin Surface mesh"):
        generate_skin_surface([[1e20,1e20,1e20]],[1])


def test_uniform_scale_and_translation_preserve_single_sphere_geometry():
    center = np.array([[2e6,-2e6,1e6]])
    r = 0.1
    out = generate_skin_surface(center, [r*r], shrink_factor=.45, subdivisions=1)
    _check(out[0] - center, out[1], out[2], 1)
    ref = generate_skin_surface([[0.,0.,0.]], [1.], shrink_factor=.45, subdivisions=1)
    # CGAL does not promise identical vertex numbering or sampling after a transform.
    # Compare the clamped sphere geometry and enclosed volume independently of ordering.
    normalized = (out[0] - center) / r
    np.testing.assert_allclose(np.linalg.norm(normalized, axis=1), 1., atol=2e-6, rtol=2e-3)
    def volume(v, f):
        tri = v[f]
        return np.einsum("ni,ni->n", tri[:, 0], np.cross(tri[:, 1], tri[:, 2])).sum() / 6
    assert volume(normalized, out[1]) == pytest.approx(volume(ref[0], ref[1]), rel=.015)

