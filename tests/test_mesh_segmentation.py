import subprocess
import sys
import textwrap

import numpy as np
import pytest

from sindre_cgal.segmentation import get_shape_diameter, segment_mesh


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


def test_native_cluster_ids_keep_disconnected_faces_together():
    vertices = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [3, 0, 0], [4, 0, 0], [3, 1, 0]]
    faces = [[3, 4, 5], [0, 1, 2]]
    kwargs = {"scores": [.5, .5], "clusters": 1}
    labels, count = segment_mesh((vertices, faces), **kwargs)
    explicit_labels, explicit_count = segment_mesh((vertices, faces), output_cluster_ids=False, **kwargs)
    np.testing.assert_array_equal(explicit_labels, labels)
    assert count == explicit_count == 2
    assert set(labels) == {0, 1}

    labels, count = segment_mesh((vertices, faces), output_cluster_ids=True, **kwargs)
    np.testing.assert_array_equal(labels, [0, 0])
    assert count == 1


def test_cluster_count_does_not_require_all_ids_to_be_used():
    labels, count = segment_mesh((V, F), scores=[0., 0., 1., 1.], clusters=2, output_cluster_ids=True)
    assert labels.shape == (4,)
    assert count == 2
    assert len(np.unique(labels)) == 1  # CGAL graph cut assigns one label on this fixture.
    assert np.all((labels >= 0) & (labels < count))


def test_cluster_ids_can_use_automatic_shape_diameter():
    labels, count = segment_mesh((V, F), clusters=1, output_cluster_ids=True)
    np.testing.assert_array_equal(labels, np.zeros(4, dtype=labels.dtype))
    assert count == 1


def test_native_segment_retains_five_argument_entry_point():
    from sindre_cgal import _mesh_segmentation
    from sindre_cgal._mesh_query import _query_mesh_arrays

    vertices, faces = _query_mesh_arrays((V, F))
    scores = np.array([[0.], [.2], [.7], [1.]])
    labels, count = _mesh_segmentation.segment(vertices, faces, scores, 2, .26)
    explicit_labels, explicit_count = _mesh_segmentation.segment(vertices, faces, scores, 2, .26, False)
    np.testing.assert_array_equal(labels, explicit_labels)
    assert count == explicit_count


def test_insufficient_effective_scores_fail_without_hanging():
    # Run in a separate interpreter to keep regression failures time-bounded.
    program = """
        import numpy as np
        from sindre_cgal import _mesh_segmentation
        from sindre_cgal._mesh_query import _query_mesh_arrays
        from sindre_cgal.segmentation import segment_mesh

        vertices, faces = _query_mesh_arrays(([[0,0,0],[2,0,0],[0,2,0],[0,0,2]], [[0,2,1],[0,1,3],[0,3,2],[1,2,3]]))
        tiny = np.nextafter(0., 1.)
        cases = [([0.] * 4, 2), ([.5] * 4, 2), ([0., 0., 1., 1.], 3),
                 ([0., tiny, 0., tiny], 2)]
        for scores, clusters in cases:
            for output_cluster_ids in (False, True):
                calls = (
                    lambda: segment_mesh((vertices, faces), scores=scores, clusters=clusters,
                                         output_cluster_ids=output_cluster_ids),
                    lambda: _mesh_segmentation.segment(vertices, faces, np.array(scores)[:, None],
                                                        clusters, .26, output_cluster_ids),
                )
                for call in calls:
                    try:
                        call()
                    except ValueError as exc:
                        if "distinct effective scores" not in str(exc):
                            raise
                    else:
                        raise AssertionError((scores, clusters, output_cluster_ids))
    """
    result = subprocess.run(
        [sys.executable, "-c", textwrap.dedent(program)],
        check=False, text=True, capture_output=True, timeout=15,
    )
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.parametrize("clusters,scores", [(1, [.5] * 4), (2, [0., 0., 1., 1.])])
def test_exactly_enough_distinct_effective_scores_are_accepted(clusters, scores):
    labels, count = segment_mesh((V, F), scores=scores, clusters=clusters, output_cluster_ids=True)
    assert count == clusters
    assert labels.shape == (4,) and np.all((labels >= 0) & (labels < count))
