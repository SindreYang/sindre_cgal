"""原生 CGAL 点、面和簇分类特征与标签后处理。"""
from operator import index

import numpy as np


def _matrix(values):
    x=np.asarray(values)
    if x.ndim!=2 or x.dtype.kind not in "biuf":
        raise ValueError("Expected a real two-dimensional numeric array")
    return np.ascontiguousarray(x,dtype=np.float64)


def _integer(value,name,lower=1,upper=np.iinfo(np.int32).max):
    if isinstance(value,(bool,np.bool_)):
        raise TypeError(f"{name} must be an integer")
    value=index(value)
    if not lower<=value<=upper:
        raise ValueError(f"{name} out of range")
    return value


def _ids(values,dimensions=1,lower=-1):
    x=np.asarray(values)
    if x.ndim!=dimensions or x.dtype.kind not in "iu":
        raise ValueError("Expected integer classification IDs")
    if x.size and (int(x.min())<lower or int(x.max())>np.iinfo(np.int32).max):
        raise ValueError("Classification ID outside int32 range")
    return np.ascontiguousarray(x,dtype=np.int32)


def _voxel(raw):
    voxel=0.0 if raw is None else float(raw)
    if raw is not None and (not np.isfinite(voxel) or voxel<=0.0):
        raise ValueError("voxel_size must be finite and positive or None")
    return voxel


def get_pointset_multiscale_features(points, *, scales=3, voxel_size=None):
    """返回 (N,F) 原生 CGAL 多尺度点特征与 F 个列名；保留点行序。

    包括局部谱、离散、高度和法向特征。voxel_size 使用坐标长度，
    None 沿用原生第一尺度局部范围。分辨率受网格和稀疏样本限制。
    """
    from ._geometry_classification_modes import multiscale_features

    return multiscale_features(_matrix(points),_integer(scales,"scales",1,8),_voxel(voxel_size))


def get_mesh_classification_features(mesh, *, scales=3, voxel_size=None):
    """返回 (F,K) 原生 CGAL 面特征与 K 个列名；每行对应原始三角面。"""
    from ._geometry_classification_modes import mesh_features
    from ._mesh_query import _query_mesh_arrays

    vertices,faces=_query_mesh_arrays(mesh)
    return mesh_features(vertices,faces,_integer(scales,"scales",1,8),_voxel(voxel_size))


def get_cluster_classification_features(points, cluster_ids, *, point_features=None):
    """返回 (排序后的簇 ID, (C,F) 特征, 列名)，忽略标签 -1。

    默认输出点数和垂向跨度；逐点特征可选，追加每列在簇内的原生
    均值和方差。簇通用特征不另行修改点或推断簇。
    """
    from ._geometry_classification_modes import cluster_features

    x=_matrix(points)
    p=np.empty((len(x),0)) if point_features is None else _matrix(point_features)
    return cluster_features(x,_ids(cluster_ids).reshape(-1,1),p)


def _classes(classes,count):
    ids=np.arange(count,dtype=np.int32) if classes is None else _ids(classes,lower=0)
    if len(ids)!=count or len(np.unique(ids))!=len(ids):
        raise ValueError("One distinct class ID is required for each score column")
    return ids


def classify_weighted_features(features, weights, effects, *, classes=None):
    """按显式权重和效应分类，返回原始类别 ID 与未校准的原生得分。

    weights 为逐列权重，0 表示禁用；effects 为 (C,F)，取值
    0 偏好高值、1 中性、2 偏好低值。classes 规定 C 个得分列的类别 ID。
    """
    from ._geometry_classification_modes import weighted_predict

    w=np.asarray(weights,dtype=np.float64)
    if w.ndim!=1:
        raise ValueError("Expected one weight per column")
    e=_ids(effects,dimensions=2,lower=0)
    labels,scores=weighted_predict(_matrix(features),np.ascontiguousarray(w).reshape(1,-1),e)
    return _classes(classes,len(e))[labels],scores


def train_weighted_feature_classifier(features, labels, *, trials=128):
    """监督返回 (类别 ID, 权重, 效应, 训练集平均 IoU)。

    -1 忽略。完整样本效应估计包括小类别；不在可用搜索权重下区分
    类别的特征被拒绝。训练集 IoU 不代表独立数据的泛化准确率。
    """
    from ._geometry_classification_modes import weighted_train

    ids,weights,effects,iou=weighted_train(
        _matrix(features),_ids(labels).reshape(-1,1),_integer(trials,"trials",1,2048)
    )
    return ids,weights.reshape(-1),effects,iou


def classify_with_local_smoothing(points, scores, *, neighbors=12, classes=None):
    """用原生 K 近邻平均分类得分，返回每点类别；包含本点。"""
    from ._geometry_classification_modes import neighborhood_classify

    p=_matrix(scores)
    ids=_classes(classes,p.shape[1])
    labels=neighborhood_classify(_matrix(points),p,_integer(neighbors,"neighbors",2),False,0.0,1)
    return ids[labels]


def classify_with_graphcut(points, scores, *, neighbors=12, strength=1.0, subdivisions=1, classes=None):
    """用原生图割修整类别标签；要求得分严格正且 XY 有有限非零面积。

    neighbors 包含本点。strength 控制相邻不同标签的代价，
    subdivisions 为最少使用的原生分区参数，不是最终分块数。
    """
    from ._geometry_classification_modes import neighborhood_classify

    p=_matrix(scores)
    ids=_classes(classes,p.shape[1])
    labels=neighborhood_classify(_matrix(points),p,_integer(neighbors,"neighbors",2),True,
                                 float(strength),_integer(subdivisions,"subdivisions",1,128))
    return ids[labels]


def evaluate_classification(ground_truth, predicted, *, classes=None):
    """返回类别、混淆矩阵、逐类指标和原生汇总指标。

    混淆矩阵是真值行/预测列；逐类依次为 precision/recall/F1/IoU。
    汇总为 accuracy/mean F1/mean IoU。真值或预测为 -1 的配对忽略。
    缺失类别某些指标可能未定义，不擅自填补为通过。
    """
    from ._geometry_classification_modes import evaluate

    truth,results=_ids(ground_truth),_ids(predicted)
    if len(truth)!=len(results):
        raise ValueError("Expected matching ground truth and predictions")
    if classes is None:
        ids=np.union1d(truth[truth>=0],results[results>=0])
    else:
        ids=_ids(classes,lower=0)
        if len(np.unique(ids))!=len(ids):
            raise ValueError("Duplicate class ID")
    remap={int(label):i for i,label in enumerate(ids)}
    try:
        a=np.array([-1 if x==-1 else remap[int(x)] for x in truth],dtype=np.int32)
        b=np.array([-1 if x==-1 else remap[int(x)] for x in results],dtype=np.int32)
    except KeyError as error:
        raise ValueError("A label is not present in classes") from error
    conf,per_class,summary=evaluate(a.reshape(-1,1),b.reshape(-1,1),len(ids))
    return ids,conf,per_class,summary.reshape(-1)
