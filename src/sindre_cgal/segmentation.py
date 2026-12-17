"""三角网格形状直径和分割。"""
import operator

import numpy as np

from sindre_cgal import _mesh_segmentation  # type: ignore
from sindre_cgal._mesh_query import _query_mesh_arrays


def get_shape_diameter(mesh, *, rays=25, cone_angle=120.0, normalized=True, allow_open=False, return_range=False):
    """返回朝外封闭曲面的逐面形状直径，用输入面的原始顺序。

    cone_angle 单位为度。默认在 CGAL 后处理后返回 [0, 1]；
    normalized=False 时返回原单位，未命中用 -1 表示。
    allow_open=True 可处理开放流形，须禁用归一化，也不代表可可靠分割。
    return_range=True 追加原生 (min, max)，归一化模式对应平滑后、线性归一化前；
    原始模式的区间保留 -1。新入口的归一化常量场按零返回。
    """
    arguments = (*_query_mesh_arrays(mesh), operator.index(rays), float(cone_angle), normalized)
    if not allow_open and not return_range:
        return _mesh_segmentation.shape_diameter(*arguments).reshape(-1)
    values, minimum, maximum = _mesh_segmentation.shape_diameter_advanced(*arguments, allow_open)
    return (values.reshape(-1), (minimum, maximum)) if return_range else values.reshape(-1)


def postprocess_shape_diameter(mesh, scores, *, return_range=False):
    """只清理已有的逐面原始 SDF，不发射射线。

    输入顺序必须对应原始三角面；值为非负有限距离，或未测到的 -1。
    返回 [0,1] 归一化值；常量结果按零处理。return_range=True 追加
    原生 CGAL 的平滑后且归一化之前的 (min, max)。不修改输入分数。
    """
    v, f = _query_mesh_arrays(mesh)
    initial = np.asarray(scores, dtype=np.float64, order="C")
    if initial.shape != (len(f),):
        raise ValueError("Expected one raw SDF per original face row")
    values, minimum, maximum = _mesh_segmentation.postprocess_shape_diameter(v, f, initial[:, None])
    return (values.reshape(-1), (minimum, maximum)) if return_range else values.reshape(-1)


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
