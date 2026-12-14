"""同一自建三角面输入下，比较绑定与直接调用 CGAL 6.2.1 的结果。"""

import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from sindre_cgal.segmentation import get_shape_diameter
from sindre_cgal.segmentation import segment_mesh

_VERTICES = np.array([[0., 0., 0.], [2., 0., 0.], [0., 3., 0.], [0., 0., 4.]])
_FACES = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])


def _run_oracle(tmp_path, vertices, faces, *, rays=25, cone=120., scores=None):
    executable = Path(os.environ["SINDRE_CGAL_PARITY_BIN"]) / (
        "segmentation_oracle.exe" if os.name == "nt" else "segmentation_oracle"
    )
    source = tmp_path / "triangles.txt"
    target = tmp_path / "direct-cgal.txt"
    with source.open("w", encoding="ascii") as stream:
        clusters = 0 if scores is None else 2
        stream.write(f"{len(vertices)} {len(faces)} {rays} {cone} {clusters} 0.26\n")
        np.savetxt(stream, vertices, fmt="%.17g")
        np.savetxt(stream, faces, fmt="%d")
        if scores is not None:
            np.savetxt(stream, scores, fmt="%.17g")
    subprocess.run([str(executable.resolve()), str(source), str(target)], check=True, timeout=30)
    return np.loadtxt(target, ndmin=2, dtype=float if scores is None else np.int64)


def _canonical(labels):
    """按首次出现顺序重编号，不改变面顺序或分组。"""
    mapping = {}
    return [mapping.setdefault(label, len(mapping)) for label in labels]


@pytest.mark.parametrize("rays,cone", [(25, 120.), (13, 90.)])
def test_shape_diameter_raw_and_postprocessed_match_direct_cgal(tmp_path, rays, cone):
    direct = _run_oracle(tmp_path, _VERTICES, _FACES, rays=rays, cone=cone)
    assert direct.shape == (2, len(_FACES))
    assert (direct[0] > 0).any()
    for normalized, reference in zip((False, True), direct):
        wrapped = get_shape_diameter((_VERTICES, _FACES), rays=rays, cone_angle=cone, normalized=normalized)
        np.testing.assert_array_equal(wrapped == -1, reference == -1)
        np.testing.assert_allclose(wrapped, reference, rtol=1e-10, atol=1e-12)


def test_segment_and_cluster_partitions_match_direct_cgal(tmp_path):
    vertices = np.concatenate([_VERTICES + [5 * i, 0, 0] for i in range(3)])
    faces = np.concatenate([_FACES + len(_VERTICES) * i for i in range(3)])
    # 三个互不连通的壳，第一与第三壳分数相同；两个分数组远离并列的决策边界。
    scores = np.repeat([0.125, 0.875, 0.125], len(_FACES))
    direct = _run_oracle(tmp_path, vertices, faces, scores=scores)
    assert direct.shape == (2, len(faces) + 1)
    for raw_clusters, row in zip((False, True), direct):
        expected = np.repeat([0, 1, 0 if raw_clusters else 2], len(_FACES)).tolist()
        labels, count = segment_mesh((vertices, faces), scores=scores, clusters=2, output_cluster_ids=raw_clusters)
        assert labels.shape == (len(faces),)
        assert count == row[0] == (2 if raw_clusters else 3)
        assert ((labels >= 0) & (labels < count)).all()
        assert _canonical(labels) == _canonical(row[1:]) == expected
