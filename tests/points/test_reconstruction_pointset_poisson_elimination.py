import numpy as np
import pytest

from sindre_cgal.reconstruction import get_pointset_poisson_indices


@pytest.mark.parametrize("dimension", [2, 3])
@pytest.mark.parametrize("progressive", [False, True])
def test_preserves_original_rows_and_count(dimension, progressive):
    points = np.random.default_rng(132).uniform(-1., 1., (90, 3))
    before = points.copy()
    result = get_pointset_poisson_indices(
        points, target_count=24, dimension=dimension, progressive=progressive
    )
    assert result.dtype == np.int32
    assert result.shape == (24,)
    assert np.unique(result).size == 24
    assert 0 <= result.min() and result.max() < len(points)
    assert np.array_equal(points, before)
    if not progressive:
        assert np.all(np.diff(result) > 0)


@pytest.mark.parametrize("progressive", [False, True])
def test_planar_samples_require_an_explicit_radius(progressive):
    rng = np.random.default_rng(99)
    coords = rng.random((120, 2))
    points = np.column_stack([coords, np.zeros(len(coords))])
    with pytest.raises(ValueError, match="box volume"):
        get_pointset_poisson_indices(points, target_count=36, progressive=progressive)
    ids = get_pointset_poisson_indices(
        points, target_count=36, maximum_radius=0.22, progressive=progressive
    )
    selected = coords[ids]
    distances = np.linalg.norm(selected[:, None] - selected[None, :], axis=-1)
    np.fill_diagonal(distances, np.inf)
    baseline = np.linalg.norm(coords[:, None] - coords[None, :], axis=-1)
    np.fill_diagonal(baseline, np.inf)
    assert distances.min(axis=1).mean() > baseline.min(axis=1).mean()
    if progressive:
        assert distances[:18, :18].min(axis=1).mean() > distances.min(axis=1).mean()


@pytest.mark.parametrize("target", [0, -1, 4, 5, True, 2.5, 2**31])
def test_invalid_target(target):
    with pytest.raises((TypeError, ValueError), match="target_count|integer"):
        get_pointset_poisson_indices(np.eye(4, 3), target_count=target)


@pytest.mark.parametrize("radius", [-1, 0, np.nan, np.inf, 1e-200, 1e200])
def test_invalid_radius(radius):
    with pytest.raises(ValueError, match="maximum_radius"):
        get_pointset_poisson_indices(np.eye(4, 3), target_count=2, maximum_radius=radius)


@pytest.mark.parametrize("dimension", [1, 4, 2.5, True])
def test_invalid_domain_dimension(dimension):
    with pytest.raises((TypeError, ValueError), match="dimension|integer"):
        get_pointset_poisson_indices(np.eye(4, 3), target_count=2, dimension=dimension)


def test_duplicate_input_is_rejected():
    points = np.vstack([np.eye(3), [0, 0, 0], [0, 0, 0]])
    with pytest.raises(ValueError, match="distinct"):
        get_pointset_poisson_indices(points, target_count=2)


def test_invalid_progressive_type_is_rejected():
    with pytest.raises(TypeError, match="progressive"):
        get_pointset_poisson_indices(np.eye(4, 3), target_count=2, progressive=1)
