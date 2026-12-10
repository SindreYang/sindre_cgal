"""CGAL 几何特征监督分类：点云特征和 ETHZ 随机森林。"""

from operator import index

import numpy as np


def _index(value, lower, upper, name):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer, not a boolean")
    value = index(value)
    if value < lower or value > upper:
        raise ValueError(f"{name} must be in [{lower}, {upper}]")
    return value


def _matrix(values):
    values = np.asarray(values)
    if values.ndim != 2 or values.dtype.kind not in "biuf":
        raise ValueError("Expected a real two-dimensional numeric array")
    return np.asarray(values, dtype=np.float64, order="C")


def get_pointset_eigenfeatures(points, *, neighbors=12):
    """返回每点三个升序的归一化局部协方差特征值，按输入行排列。

    使用 CGAL Classification 的近邻和局部谱估计；neighbors 包含查询点，
    范围为 [3,N]。要求互异有限坐标。CGAL 压缩了两个归一化值，因此每项
    有约 1/255 量级误差；这是分类特征，不是通用高精度特征值求解器。
    """
    from ._geometry_classification import eigenfeatures

    return eigenfeatures(
        _matrix(points),
        _index(neighbors, 3, np.iinfo(np.int32).max, "neighbors"),
    )


class GeometryRandomForest:
    """以 CGAL ETHZ 随机森林学习点或网格等几何元素的数值特征。

    features 是 (N,F) 有限特征，内部使用 CGAL 原生 float32；labels 是
    (N,) 整数类别编号，-1 表示训练时忽略，至少有两个已标注类别。
    训练完成后可多次预测其它同列定义的数据，不保留原训练数组。
    无 OpenCV、模型文件或图割依赖；不保证小样本上的分类准确率。
    """

    def __init__(self, features, labels, *, trees=25, max_depth=20):
        from ._geometry_classification import Forest

        labels = np.asarray(labels)
        if labels.ndim != 1 or labels.dtype.kind not in "ui":
            raise ValueError("Expected a one-dimensional integer label array")
        if labels.size and (int(labels.min()) < -1 or int(labels.max()) > np.iinfo(np.int32).max):
            raise ValueError("Expected labels -1 or nonnegative int32 IDs")
        self._native = Forest(
            _matrix(features),
            np.asarray(labels, dtype=np.int32, order="C"),
            _index(trees, 1, 2048, "trees"),
            _index(max_depth, 1, 64, "max_depth"),
        )

    def get_classes(self):
        """返回排序后的原始类别编号，也是预测概率的列顺序。"""
        return self._native.classes()

    def predict(self, features):
        """返回各行的原始类别编号；得分相同时优先较小编号。"""
        return self._native.predict(_matrix(features))

    def predict_proba(self, features):
        """返回 (Q,C) 森林分类得分；每行和约为 1，不代表独立校准的置信度。"""
        return self._native.predict_proba(_matrix(features))
