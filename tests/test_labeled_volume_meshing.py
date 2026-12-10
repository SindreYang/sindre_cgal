"""非周期体网格：多材料邻接、正向外/内界面及解析体积。"""

from collections import defaultdict

import numpy as np
import pytest

from compas_cgal.labeled_volume_meshing import generate_labeled_volume_mesh


def _sphere(n, radius, center=(0.5, 0.5, 0.5)):
    p = np.indices((n, n, n), dtype=float) / (n - 1)
    c = np.asarray(center).reshape(3, 1, 1, 1)
    return ((p - c) ** 2).sum(0) - radius * radius


def _check(out, expected_bounds, ids):
    v, t, m, f, regions = out
    lo, hi = map(np.asarray, expected_bounds)
    assert np.isfinite(v).all() and np.all(v >= lo) and np.all(v <= hi)
    assert t.shape == (len(t), 4) and f.shape == (len(f), 3)
    assert v.dtype == np.float64 and t.dtype == f.dtype == m.dtype == regions.dtype == np.int32
    assert m.shape == (len(t),) and regions.shape == (len(f), 2)
    assert set(m) == set(ids) and np.unique(t).tolist() == list(range(len(v)))
    geom = v[t]
    dv = np.linalg.det(geom[:, 1:] - geom[:, :1]) / 6
    assert np.all(dv > -1e-15) and np.count_nonzero(dv <= 0) <= 2
    neighbors = defaultdict(list)
    for i, c in enumerate(t):
        for j in range(len(c)):
            face = tuple(sorted(np.delete(c, j)))
            neighbors[face].append((m[i], c[j]))
    assert set(map(len, neighbors.values())) == {1, 2}
    expected = {}
    for face, adj in neighbors.items():
        if len(adj) == 1:
            expected[face] = (adj[0][0], 0)
        elif adj[0][0] != adj[1][0]:
            expected[face] = tuple(sorted(x[0] for x in adj))
    assert len(expected) == len(f)
    for face, pair in zip(f, regions):
        key = tuple(sorted(face))
        assert expected.pop(key) == tuple(pair)
        xyz = v[face]
        normal = np.cross(xyz[1] - xyz[0], xyz[2] - xyz[0])
        for label, opp in neighbors[key]:
            dot = np.dot(normal, v[opp] - xyz[0])
            assert dot < 1e-14 if label == pair[0] else dot > -1e-14
    assert not expected
    return {key: dv[m == key].sum() for key in ids}


def _unit_kwargs(n):
    return {"spacing": (1 / (n - 1),) * 3, "cell_size": 0.09, "facet_size": 0.065, "facet_distance": 0.005}


def test_priority_nested_two_materials_analytic_volume():
    n = 23
    fields = np.stack([_sphere(n, 0.175), _sphere(n, 0.33)])
    raw = fields.copy()
    ids = [11, 7]
    out = generate_labeled_volume_mesh(fields, material_ids=ids, **_unit_kwargs(n))
    dv = _check(out, ((0, 0, 0), (1, 1, 1)), ids)
    assert set(map(tuple, out[-1])) == {(7, 0), (7, 11)}
    assert dv[11] == pytest.approx(4 * np.pi * 0.175**3 / 3, abs=0.003)
    assert dv[7] + dv[11] == pytest.approx(4 * np.pi * 0.33**3 / 3, abs=0.007)
    np.testing.assert_array_equal(fields, raw)


def test_three_materials_with_custom_label_order_and_world_scale():
    n = 18
    fields = np.stack([_sphere(n, 0.13), _sphere(n, 0.235), _sphere(n, 0.36)])
    ids = [30, 10, 20]
    phase = generate_labeled_volume_mesh(
        fields, material_ids=ids, origin=(5.0, -3.0, 2.0), spacing=(2 / (n - 1), 1.5 / (n - 1), 1 / (n - 1)), cell_size=0.15, facet_size=0.10, facet_distance=0.008
    )
    q = _check(phase, ((5, -3, 2), (7, -1.5, 3)), ids)
    assert set(map(tuple, phase[-1])) == {(10, 30), (10, 20), (20, 0)}
    assert sum(q.values()) == pytest.approx(3 * 4 * np.pi * 0.36**3 / 3, abs=0.035)


def test_two_disconnected_islands_survive_same_material_label():
    n = 23
    left = _sphere(n, 0.132, (0.26, 0.5, 0.5))
    right = _sphere(n, 0.13, (0.72, 0.5, 0.5))
    out = generate_labeled_volume_mesh(np.minimum(left, right), **_unit_kwargs(n))
    volume = _check(out, ((0, 0, 0), (1, 1, 1)), [1])
    assert set(map(tuple, out[-1])) == {(1, 0)}
    centroids = out[0][out[1]].mean(1)
    assert np.any(centroids[:, 0] < 0.37) and np.any(centroids[:, 0] > 0.67)
    assert not np.any((centroids[:, 0] > 0.4) & (centroids[:, 0] < 0.57))
    assert volume[1] == pytest.approx(4 * np.pi * (0.132**3 + 0.13**3) / 3, abs=0.004)


@pytest.mark.parametrize(
    "case,msg",
    [
        ("empty", "grid fields"),
        ("small", "four"),
        ("nonfinite", "finite"),
        ("touch", "grid boundary"),
        ("zero_boundary", "grid boundary"),
        ("hidden", "hidden"),
        ("duplicate_id", "distinct"),
        ("fraction_id", "integer"),
        ("overflow_id", "positive"),
    ],
)
def test_invalid_fields_are_rejected(case, msg):
    n = 12
    fields = np.stack([_sphere(n, 0.12), _sphere(n, 0.3)])
    kwargs = _unit_kwargs(n)
    if case == "empty":
        fields = fields[:0]
    if case == "small":
        fields = fields[:, :3]
    if case == "nonfinite":
        fields[0, 4, 4, 4] = np.nan
    if case == "touch":
        fields[0, 0, 0, 0] = -1
    if case == "zero_boundary":
        fields[0, 0, 0, 0] = 0
    if case == "hidden":
        fields = fields[::-1]
    if case == "duplicate_id":
        kwargs["material_ids"] = [2, 2]
    if case == "fraction_id":
        kwargs["material_ids"] = [1.0, 2.0]
    if case == "overflow_id":
        kwargs["material_ids"] = [1, 2**31]
    with pytest.raises(ValueError, match=msg):
        generate_labeled_volume_mesh(fields, **kwargs)


@pytest.mark.parametrize(
    "updates,msg",
    [
        ({"cell_size": 0}, "criteria"),
        ({"facet_angle": 40}, "criteria"),
        ({"spacing": (0, 1, 1)}, "spacing"),
        ({"origin": (0, 0)}, "origin"),
        ({"origin": (1e25, 0, 0)}, "representable"),
        ({"max_vertices": 2}, "budget"),
    ],
)
def test_bad_geometry_controls(updates, msg):
    n = 12
    with pytest.raises(ValueError, match=msg):
        generate_labeled_volume_mesh(_sphere(n, 0.32), **(_unit_kwargs(n) | updates))


def test_budget_failure_is_not_partial_success():
    n = 18
    with pytest.raises(RuntimeError, match="budget|vertices"):
        generate_labeled_volume_mesh(_sphere(n, 0.32), **(_unit_kwargs(n) | {"max_vertices": 20}))


def test_triple_junction_does_not_return_bad_interface_labels():
    n = 24
    fields = np.stack([_sphere(n, 0.26, (0.39, 0.5, 0.5)), _sphere(n, 0.26, (0.61, 0.5, 0.5))])
    try:
        out = generate_labeled_volume_mesh(fields, material_ids=[3, 8], **_unit_kwargs(n))
    except RuntimeError as exc:
        # 6.2.1 对这个相交样本可能给内部片编号与相邻材料不一致；不得返回。
        assert "interface patch and adjacent material labels disagree" in str(exc)
    else:
        _check(out, ((0, 0, 0), (1, 1, 1)), [3, 8])
        assert set(map(tuple, out[-1])) == {(3, 0), (3, 8), (8, 0)}
