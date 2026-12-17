"""二维最优传输重建：开放图、输入识别、质量与折叠预算。"""

from collections import Counter

import numpy as np
import pytest

from sindre_cgal.transport_reconstruction import reconstruct_pointset_2d


def _stair():
    points = np.vstack(
        [
            np.column_stack([np.linspace(0, 1, 20, endpoint=False), np.zeros(20)]),
            np.column_stack([np.ones(20), np.linspace(0, 1, 20, endpoint=False)]),
            np.column_stack([np.linspace(1, 2, 21), np.ones(21)]),
        ]
    )
    return points


def _check(points, output):
    v, e, iso, src, stats = output
    assert v.ndim == 2 and len(v) and v.shape[1] == 2 and v.dtype == np.float64
    assert e.shape == (len(e), 2) and e.dtype == np.int32
    assert iso.shape == (len(iso),) and iso.dtype == np.int32
    assert src.shape == (len(v),) and src.dtype == np.int32
    assert np.isfinite(v).all() and len(np.unique(v, axis=0)) == len(v)
    assert len(np.unique(e, axis=0)) == len(e) and np.all(e[:, 0] < e[:, 1])
    assert np.all((e >= 0) & (e < len(v)))
    np.testing.assert_array_equal(np.sort(iso), np.setdiff1d(np.arange(len(v)), e))
    np.testing.assert_array_equal(v[src >= 0], np.asarray(points)[src[src >= 0]])
    assert stats["remaining_candidate_vertices"] >= len(v)
    assert stats["collapses"] >= 0
    assert stats["stop_reason"] in {"target_reached", "collapse_budget", "no_feasible_collapse"}


def test_reconstructs_sparse_open_stair():
    points = _stair()
    output = reconstruct_pointset_2d(points, target_vertices=8)
    _check(points, output)
    v, e, iso, src, stats = output
    assert stats == {"collapses": len(points) - 8, "remaining_candidate_vertices": 8, "stop_reason": "target_reached"}
    assert len(e) > 2
    degrees = Counter(e.flatten())
    assert any(d == 1 for d in degrees.values())
    assert not np.any(src < 0)


def test_collinear_reconstruction():
    points = np.column_stack([np.linspace(-1, 1, 31), np.zeros(31)])
    output = reconstruct_pointset_2d(points, target_vertices=2)
    _check(points, output)
    v, e, iso, _, _ = output
    np.testing.assert_array_equal(v, points[[0, -1]])
    np.testing.assert_array_equal(e, [[0, 1]])
    assert len(iso) == 0


def test_quality_budget_limits_actual_collapses():
    x = _stair()
    rng = np.random.default_rng(83)
    x += rng.normal(0, 0.009, x.shape)
    tight = reconstruct_pointset_2d(x, wasserstein_tolerance=0.005, max_collapses=500)
    loose = reconstruct_pointset_2d(x, wasserstein_tolerance=0.1, max_collapses=500)
    bounded = reconstruct_pointset_2d(x, wasserstein_tolerance=0.1, max_collapses=3, target_vertices=4)
    for out in (tight, loose, bounded):
        _check(x, out)
    assert tight[-1]["collapses"] < loose[-1]["collapses"]
    assert bounded[-1] == {"collapses": 3, "remaining_candidate_vertices": len(x) - 3, "stop_reason": "collapse_budget"}


def test_duplicate_mass_aggregation_and_first_input_row():
    x = _stair()
    x2 = np.vstack([x, x[3], x[5]])
    m = np.ones(len(x))
    m[[3, 5]] = 2
    out = reconstruct_pointset_2d(x, masses=m, target_vertices=8)
    dupe = reconstruct_pointset_2d(x2, target_vertices=8)
    _check(x, out)
    _check(x2, dupe)
    assert all(np.array_equal(a, b) for a, b in zip(out[:4], dupe[:4]))
    assert out[-1] == dupe[-1]
    skip = reconstruct_pointset_2d(x2, max_collapses=0)
    _check(x2, skip)
    assert len(skip[0]) == len(x) and len(skip[1]) == 0
    assert set(skip[3]) == set(range(len(x)))


def test_relocations_mark_new_output_positions():
    x = _stair()
    rng = np.random.default_rng(31)
    x += rng.normal(0, 0.015, x.shape)
    out = reconstruct_pointset_2d(x, target_vertices=8, relocation_steps=2)
    _check(x, out)
    assert np.count_nonzero(out[3] == -1) > 0


@pytest.mark.parametrize(
    "kwargs",
    [
        {},
        {"target_vertices": 0},
        {"max_collapses": -1},
        {"wasserstein_tolerance": -1},
        {"wasserstein_tolerance": np.inf},
        {"max_collapses": 2, "relocation_steps": 11},
    ],
)
def test_invalid_stop_conditions(kwargs):
    with pytest.raises(ValueError, match="Invalid transport"):
        reconstruct_pointset_2d(_stair(), **kwargs)


@pytest.mark.parametrize(
    "points,masses,match",
    [
        ([[0, 0]], None, "finite"),
        ([[0, 0], [0, 0]], None, "distinct"),
        ([[0, 0], [np.inf, 0]], None, "finite"),
        ([[0, 0], [1, 0]], [1, 0], "positive"),
        ([[0, 0], [1, 0]], [1, 1, 1], "masses"),
        ([[0, 0], [1, 0]], [1e-320, 1e300], "mass ratio"),
        ([[0, 0, 0], [1, 0, 0]], None, "sample points"),
    ],
)
def test_invalid_samples(points, masses, match):
    with pytest.raises(ValueError, match=match):
        reconstruct_pointset_2d(points, masses=masses, target_vertices=2)


def test_independent_global_relocation_changes_fitted_coordinates_not_collapse_count():
    x = _stair() + np.random.default_rng(31).normal(0, 0.015, _stair().shape)
    plain = reconstruct_pointset_2d(x, target_vertices=8)
    fitted = reconstruct_pointset_2d(x, target_vertices=8, global_relocation_steps=2)
    _check(x, fitted)
    assert fitted[-1] == plain[-1]
    assert np.any(fitted[3] == -1)
    assert np.all(plain[3] >= 0)


def test_native_candidate_sampling_is_repeatable_per_call_and_keeps_budget():
    x = _stair()
    params = dict(max_collapses=5, random_sample_size=15, random_seed=81)
    a = reconstruct_pointset_2d(x, **params)
    other = reconstruct_pointset_2d(x, **{**params, "random_seed": 21})
    b = reconstruct_pointset_2d(x, **params)
    for output in (a, other, b):
        _check(x, output)
        assert 0 < output[-1]["collapses"] <= 5
    for actual, expected in zip(a[:4], b[:4]):
        np.testing.assert_array_equal(actual, expected)
    assert a[-1] == b[-1]


def test_disable_native_flips_preserves_an_open_collinear_graph():
    x = np.column_stack([np.linspace(-1., 1., 31), np.zeros(31)])
    out = reconstruct_pointset_2d(x, target_vertices=2, use_flip=False)
    _check(x, out)
    assert out[-1]["stop_reason"] == "target_reached"
    np.testing.assert_allclose(out[0], x[[0, -1]])
    np.testing.assert_array_equal(out[1], [[0, 1]])


def test_relevance_filters_transport_plan_on_noisy_samples():
    x = _stair() + np.random.default_rng(83).normal(0, 0.029, _stair().shape)
    retained = reconstruct_pointset_2d(x, max_collapses=4, relevance=0.01)
    filtered = reconstruct_pointset_2d(x, max_collapses=4, relevance=100.0)
    _check(x, retained)
    _check(x, filtered)
    assert len(retained[1]) >= 1
    assert len(filtered[1]) < len(retained[1])


@pytest.mark.parametrize("params", [
    {"global_relocation_steps": -1}, {"global_relocation_steps": 11},
    {"random_sample_size": 10001}, {"random_sample_size": -1},
    {"random_seed": 0}, {"random_sample_size": 15, "random_seed": -1},
    {"random_sample_size": 15, "random_seed": 2**32},
    {"use_flip": 2}, {"relevance": 0}, {"relevance": np.nan},
])
def test_invalid_advanced_options(params):
    with pytest.raises(ValueError):
        reconstruct_pointset_2d(_stair(), target_vertices=8, **params)
