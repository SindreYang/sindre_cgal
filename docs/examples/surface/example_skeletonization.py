"""从闭合长方体提取骨架和原顶点映射。"""

import numpy as np

from sindre_cgal.skeletonization import get_mesh_skeleton_graph

vertices = np.array(
    [
        [0.0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ]
)
faces = np.array(
    [
        [0, 2, 1],
        [0, 3, 2],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [1, 2, 6],
        [1, 6, 5],
        [2, 3, 7],
        [2, 7, 6],
        [3, 0, 4],
        [3, 4, 7],
    ],
    dtype=np.int32,
)
vertices[:, 0] *= 4
nodes, edges, source_groups = get_mesh_skeleton_graph((vertices, faces))
assert len(nodes) > 1 and len(edges) > 0
assert np.all((edges >= 0) & (edges < len(nodes)))
np.testing.assert_array_equal(np.sort(np.concatenate(source_groups)), np.arange(len(vertices)))

print("从闭合长方体提取骨架和原顶点映射：验证通过")
