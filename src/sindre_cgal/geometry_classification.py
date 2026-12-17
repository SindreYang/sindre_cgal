"""CGAL 几何特征监督分类：点云特征和 ETHZ 随机森林。"""

import hashlib
import struct
import sys
from operator import index

import numpy as np

from .geometry_classification_modes import classify_weighted_features as classify_weighted_features
from .geometry_classification_modes import classify_with_graphcut as classify_with_graphcut
from .geometry_classification_modes import classify_with_local_smoothing as classify_with_local_smoothing
from .geometry_classification_modes import evaluate_classification as evaluate_classification
from .geometry_classification_modes import get_cluster_classification_features as get_cluster_classification_features
from .geometry_classification_modes import get_mesh_classification_features as get_mesh_classification_features
from .geometry_classification_modes import get_pointset_multiscale_features as get_pointset_multiscale_features
from .geometry_classification_modes import train_weighted_feature_classifier as train_weighted_feature_classifier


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


_FOREST_MAGIC=b"SCG-RF1\0"
_FOREST_CGAL_VERSION=1060211000
_FOREST_ABI=1  # Little-endian, int32 labels, IEEE binary32 native classifier layout.
_FOREST_HEADER=struct.Struct("<8sIIII32s")
_FOREST_MAX_LABELS=128
_FOREST_MAX_BYTES=8*1024*1024


def _split_saved_forest(payload):
    if type(payload) is not bytes:
        raise TypeError("Saved forest configuration must be immutable bytes")
    if not _FOREST_HEADER.size<=len(payload)<=_FOREST_HEADER.size+4*_FOREST_MAX_LABELS+_FOREST_MAX_BYTES:
        raise ValueError("Saved forest configuration exceeds its length budget")
    magic,version,abi,n_classes,n_bytes,digest=_FOREST_HEADER.unpack_from(payload)
    if magic!=_FOREST_MAGIC or version!=_FOREST_CGAL_VERSION or abi!=_FOREST_ABI or sys.byteorder!="little":
        raise ValueError("Unsupported saved ETHZ forest format or ABI")
    data_at=_FOREST_HEADER.size+4*n_classes
    if not 2<=n_classes<=_FOREST_MAX_LABELS or not 36<=n_bytes<=_FOREST_MAX_BYTES or data_at+n_bytes!=len(payload):
        raise ValueError("Saved forest counts do not match its length")
    if hashlib.sha256(memoryview(payload)[_FOREST_HEADER.size:]).digest()!=digest:
        raise ValueError("Saved forest data checksum mismatch")
    classes=np.frombuffer(payload,dtype="<i4",count=n_classes,offset=_FOREST_HEADER.size)
    if (classes<0).any() or (classes[1:]<=classes[:-1]).any():
        raise ValueError("Saved forest class IDs must increase and be nonnegative")
    return classes,payload[data_at:]


def _predict_saved_forest(payload,features,probabilities):
    from ._geometry_classification import _predict_saved_configuration_worker
    from .isolation import _is_single_task_worker

    if not _is_single_task_worker():
        raise RuntimeError("Saved ETHZ forests require a single-task worker")
    classes,raw=_split_saved_forest(payload)
    labels,scores=_predict_saved_configuration_worker(raw,classes,features,probabilities)
    return scores if probabilities else labels


class SavedGeometryRandomForest:
    """已校验的可信模型快照。只有预测时才在一次性子进程原生载入。

    仅接收本库当前 CGAL 6.2.1 原生配置封套，不能导入裸流、旧版配置
    或第三方模型。同 ABI 下仍须使用与训练相同含义和顺序的特征列。
    SHA-256 检查损坏，不认证来源。不能因通过检查而信任未知模型文件。
    """

    def __init__(self,payload,*,trusted=False):
        from ._geometry_classification import _saved_configuration_info

        if trusted is not True:
            raise ValueError("Only load a trusted configuration from GeometryRandomForest.save_configuration")
        classes,raw=_split_saved_forest(payload)
        self._width,self._trees,self._depth=_saved_configuration_info(raw,len(classes))
        self._classes=classes
        self._payload=payload

    def get_classes(self):
        """返回原训练类编号，顺序与概率列对应。"""
        return self._classes.copy()

    def _predict(self,features,probabilities,timeout):
        from .isolation import IsolatedAlgorithmPool

        query=_matrix(features)
        rows,cols=query.shape
        if (cols!=self._width or rows>100000 or query.size>2000000
                or rows*len(self._classes)>2000000 or rows*self._trees*(self._depth+1)>32000000):
            raise ValueError("Saved ETHZ forest prediction exceeds its shape or work budget")
        if not np.isfinite(query).all() or (np.abs(query)>np.finfo(np.float32).max).any():
            raise ValueError("Expected finite query features in float32 range")
        return IsolatedAlgorithmPool.run_once(
            "sindre_cgal.geometry_classification:_predict_saved_forest",
            self._payload,query,probabilities,timeout=timeout,
        )

    def predict(self,features,*,timeout=120.0):
        """在一次性子进程载入模型，再返回各行原类别标签。"""
        return self._predict(features,False,timeout)

    def predict_proba(self,features,*,timeout=120.0):
        """在一次性子进程载入模型，再返回各行原生分类得分。"""
        return self._predict(features,True,timeout)


class GeometryRandomForest:
    """以 CGAL ETHZ 随机森林学习点或网格等几何元素的数值特征。

    features 是 (N,F) 有限特征，内部使用 CGAL 原生 float32；labels 是
    (N,) 整数类别编号，-1 表示训练时忽略，至少有两个已标注类别。
    训练完成后可多次预测其它同列定义的数据，不保留原训练数组。
    训练和直接预测不需 OpenCV 或模型文件；不保证小样本上的分类准确率。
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

    def save_configuration(self):
        """返回此模型的当前版本二进制快照，可用 Path.write_bytes 保存。"""
        native=self._native.save_configuration()
        classes=np.asarray(self.get_classes(),dtype="<i4",order="C")
        body=classes.tobytes()+native
        return _FOREST_HEADER.pack(
            _FOREST_MAGIC,_FOREST_CGAL_VERSION,_FOREST_ABI,len(classes),len(native),
            hashlib.sha256(body).digest(),
        )+body

    @staticmethod
    def load_configuration(payload,*,trusted=False):
        """校验本库保存的可信快照。不在调用进程反序列化 CGAL 原生状态。"""
        return SavedGeometryRandomForest(payload,trusted=trusted)

    def get_classes(self):
        """返回排序后的原始类别编号，也是预测概率的列顺序。"""
        return self._native.classes()

    def predict(self, features):
        """返回各行的原始类别编号；得分相同时优先较小编号。"""
        return self._native.predict(_matrix(features))

    def predict_proba(self, features):
        """返回 (Q,C) 森林分类得分；每行和约为 1，不代表独立校准的置信度。"""
        return self._native.predict_proba(_matrix(features))
