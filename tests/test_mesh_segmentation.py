import numpy as np
import pytest

from compas_cgal.segmentation import get_shape_diameter, segment_mesh


V = [[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]]
F = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]


def test_shape_diameter_raw_and_normalized():
    raw = get_shape_diameter((V, F), normalized=False)
    assert raw.shape == (4,) and np.isfinite(raw).all() and (raw > 0).any()
    normalized = get_shape_diameter((V, F))
    assert normalized.shape == raw.shape and np.all((normalized >= 0) & (normalized <= 1))


def test_segmentation_reuses_face_scores():
    labels, count = segment_mesh((V, F), scores=[0, .2, .7, 1], clusters=2)
    assert labels.shape == (4,)
    assert count == np.unique(labels).size
    assert np.all((labels >= 0) & (labels < count))


def test_sdf_rejects_open_mesh():
    with pytest.raises(ValueError, match="closed"):
        get_shape_diameter((V, F[:-1]))


@pytest.mark.parametrize("scores", [[0., .2], [0., -.1, .7, 1.], [0., .1, np.nan, 1.]])
def test_segmentation_rejects_bad_scores(scores):
    with pytest.raises(ValueError, match="score"):
        segment_mesh((V, F), scores=scores, clusters=2)
