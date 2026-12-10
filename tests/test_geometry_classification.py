"""CGAL 几何分类：原生特征、留出样本、数组合同和并发推理。"""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from compas_cgal.geometry_classification import (
    GeometryRandomForest,
    get_pointset_eigenfeatures,
)


def supervised_features():
    rng = np.random.default_rng(122)
    center = np.repeat([-4., 0., 4.], 240)
    x = center[:, None] + rng.normal(0, .25, (len(center), 2))
    y = np.repeat([4, 12, 990_001], 240)
    order = rng.permutation(len(y))
    return x[order], y[order]


def test_held_out_classification_and_feature_lifetime():
    x, y = supervised_features()
    ignored = np.column_stack((np.linspace(-6, 6, 200), np.linspace(-6, 6, 200)))
    training = np.vstack((ignored, x[:500]))
    labels = np.r_[np.full(len(ignored), -1), y[:500]]
    model = GeometryRandomForest(training, labels, trees=36, max_depth=16)
    training[:] = np.nan  # 训练数据不再被原生模型引用。
    labels[:] = -1
    prediction = model.predict(x[500:])
    scores = model.predict_proba(x[500:])
    classes = model.get_classes()
    np.testing.assert_array_equal(classes, [4, 12, 990_001])
    assert (prediction == y[500:]).mean() > .99
    assert scores.shape == (220, 3)
    assert (scores >= 0).all() and (scores <= 1).all()
    np.testing.assert_allclose(scores.sum(axis=1), 1, atol=1e-6)
    np.testing.assert_array_equal(prediction, classes[scores.argmax(axis=1)])
    classes[:] = -1
    np.testing.assert_array_equal(model.get_classes(), [4, 12, 990_001])


def test_reusable_concurrent_prediction_and_empty_queries():
    x, y = supervised_features()
    model = GeometryRandomForest(x[:300], y[:300])
    queries = [x[i:i+40] for i in range(300, 701, 40)]
    expected = [model.predict_proba(q) for q in queries]
    with ThreadPoolExecutor(max_workers=4) as pool:
        observed = list(pool.map(model.predict_proba, queries))
    for a, e in zip(observed, expected):
        np.testing.assert_array_equal(a, e)
    assert model.predict(np.empty((0, 2))).shape == (0,)
    assert model.predict_proba(np.empty((0, 2))).shape == (0, 3)


def test_geometry_line_vs_plane_on_native_eigenfeatures():
    x = np.linspace(-1., 1., 120)
    line = np.column_stack((x, np.zeros_like(x), np.zeros_like(x))) + [10., 0, 0]
    s, t = np.meshgrid(np.linspace(-1., 1., 16), np.linspace(-1., 1., 16))
    plane = np.column_stack((s.ravel(), t.ravel(), np.zeros(s.size)))
    p = np.vstack((line, plane))
    f = get_pointset_eigenfeatures(p, neighbors=14)
    assert f.shape == (len(p), 3)
    assert (f >= 0).all() and (np.diff(f, axis=1) >= 0).all()
    np.testing.assert_allclose(f.sum(axis=1), 1, atol=2e-7)
    np.testing.assert_allclose(f[:len(line)], np.tile([0, 0, 1], (len(line), 1)), atol=.004)
    # 8 位压缩可能把理论上的零最小值抬高约 2/255。
    assert f[len(line):, 0].max() < .01
    assert f[len(line):, 1].min() > .13
    original = np.r_[np.full(len(line), 18), np.full(len(plane), 29)]
    labels = original.copy()
    labels[::3] = -1
    model = GeometryRandomForest(f, labels)
    np.testing.assert_array_equal(model.predict(f[::3]), original[::3])


@pytest.mark.parametrize("case", [
    "empty", "no_classes", "one_class", "label_shape", "label_float", "label_below",
    "label_uint_overflow", "width", "length", "trees", "depth", "nonfinite", "float32_overflow", "complex",
])
def test_classifier_invalid_training(case):
    x, y = supervised_features()
    settings = {}
    if case == "empty":
        x, y = x[:0], y[:0]
    if case == "no_classes":
        y[:] = -1
    if case == "one_class":
        y[:] = 17
    if case == "label_shape":
        y = y.reshape(-1, 1)
    if case == "label_float":
        y = y.astype(float)
    if case == "label_below":
        y[0] = -2
    if case == "label_uint_overflow":
        y = y.astype(np.uint64)
        y[0] = 2**63
    if case == "width":
        x = x[:, :0]
    if case == "length":
        y = y[:-1]
    if case == "trees":
        settings["trees"] = 0
    if case == "depth":
        settings["max_depth"] = 65
    if case == "nonfinite":
        x[3, 0] = np.inf
    if case == "float32_overflow":
        x[3, 0] = 2.0**128
    if case == "complex":
        x = x.astype(complex)+1j
    with pytest.raises(ValueError):
        GeometryRandomForest(x, y, **settings)


def test_query_width_and_nonfinite_validation():
    x, y = supervised_features()
    model = GeometryRandomForest(x,y)
    with pytest.raises(ValueError):
        model.predict(x[:, :1])
    with pytest.raises(ValueError):
        model.predict_proba([[0, np.nan]])


@pytest.mark.parametrize("case", ["neighbors_small", "neighbors_large", "dim", "duplicate",
                                   "nan", "insufficient"])
def test_eigenfeatures_invalid_geometry(case):
    p = np.array([[1, 0, 0], [0., 2., 0.], [0., 0., 1.], [0., 0., 0.]])
    k = 3
    if case == "neighbors_small":
        k = 2
    if case == "neighbors_large":
        k = 5
    if case == "dim":
        p = p[:, :2]
    if case == "duplicate":
        p[0] = p[1]
    if case == "nan":
        p[0, 0] = np.nan
    if case == "insufficient":
        p = p[:2]
    with pytest.raises(ValueError):
        get_pointset_eigenfeatures(p, neighbors=k)
