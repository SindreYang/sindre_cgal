"""三角网格形状直径和分割。"""
import operator

import numpy as np

from sindre_cgal import _mesh_segmentation  # type: ignore
from sindre_cgal._mesh_query import _query_mesh_arrays


def get_shape_diameter(mesh, *, rays=25, cone_angle=120.0, normalized=True):
    """返回朝外封闭曲面的逐面形状直径，用输入面的原始顺序。

    cone_angle 单位为度。默认在 CGAL 后处理后返回 [0, 1]；
    normalized=False 时返回原单位，单个没有命中的面用 -1 表示。
    """
    return _mesh_segmentation.shape_diameter(
        *_query_mesh_arrays(mesh), operator.index(rays), float(cone_angle), normalized,
    ).reshape(-1)


def segment_mesh(mesh, *, scores=None, clusters=None, smoothing=0.26, output_cluster_ids=False):
    """按形状直径切分曲面，返回逐面分区标签及实际分区数量。

    可复用提前计算的 [0, 1] 逐面分数，省去重新发射射线。
    默认返回连通分区，数量不一定等于 clusters；同一聚类的各连通区域分别编号。
    output_cluster_ids=True 时返回 CGAL 的聚类标签和请求的聚类数量，
    不按连通性拆分。同一标签可跨多个连通区域，也可能有未使用的标签。
    clusters 超出 CGAL 对数归一化后可区分的分数数量时，抛出 ValueError。
    """
    vertices, faces = _query_mesh_arrays(mesh)
    if clusters is None:
        clusters = min(5, len(faces))
    if scores is None:
        scores = get_shape_diameter((vertices, faces))
    values = np.asarray(scores, dtype=np.float64, order="C")
    if values.ndim != 1 or len(values) != len(faces):
        raise ValueError("Expected one normalized score per face")
    labels, count = _mesh_segmentation.segment(
        vertices, faces, values[:, None], operator.index(clusters), float(smoothing), output_cluster_ids,
    )
    return labels.reshape(-1), count
