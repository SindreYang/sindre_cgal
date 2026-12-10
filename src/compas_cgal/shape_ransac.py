"""点云 Efficient RANSAC 几何基元检测。"""
from operator import index
from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray


class PlaneModel(NamedTuple):
    """单位法向和平面常数；方程为 normal · x + offset = 0。"""

    normal: NDArray[np.float64]
    offset: float


class SphereModel(NamedTuple):
    """球心与半径，使用原坐标单位。"""

    center: NDArray[np.float64]
    radius: float


class CylinderModel(NamedTuple):
    """圆柱轴上的一点、单位方向和半径；轴的正负方向等价。"""

    axis_point: NDArray[np.float64]
    axis_direction: NDArray[np.float64]
    radius: float


class ConeModel(NamedTuple):
    """锥顶、从锥顶指向锥体的轴向、轴线至锥面半角（弧度）。"""

    apex: NDArray[np.float64]
    axis_direction: NDArray[np.float64]
    half_angle: float


class TorusModel(NamedTuple):
    """环心、单位对称轴、主半径和管半径。"""

    center: NDArray[np.float64]
    axis_direction: NDArray[np.float64]
    major_radius: float
    minor_radius: float


def detect_pointset_shapes_ransac(
    points, normals, *, epsilon, cluster_epsilon, min_points=10, normal_angle=25.0,
    probability=0.05, models=("plane", "sphere", "cylinder", "cone", "torus"), seed=0,
):
    """返回 (labels, models)，标签按原始点行序排列，-1 表示未分配。

    points 和 normals 为同形 (N,3)；位置互异、法向不为零，法向无需指定
    正负朝向。模型列表按标签索引，由 PlaneModel、SphereModel 等类型构成。
    epsilon 是 CGAL 候选评分距离，最终全局评分按上游使用 3*epsilon；
    cluster_epsilon 为三维欧氏连通距离。两距离均以原坐标单位输入。
    normal_angle 为法向允许偏差（度）；min_points 至少为 10。
    probability 越小搜索越充分，范围 (0,1)。uint32 种子在相同构建和输入下
    重现检测顺序，不修改调用方数组或其它 CGAL 调用的随机流。
    """
    from ._shape_ransac import detect

    codes = {"plane": 1, "sphere": 2, "cylinder": 4, "cone": 8, "torus": 16}
    requested = (models,) if isinstance(models, str) else tuple(models)
    if not requested or any(not isinstance(v, str) or v not in codes for v in requested):
        raise ValueError("Expected one or more supported RANSAC primitive names")
    if len(set(requested)) != len(requested):
        raise ValueError("Repeated RANSAC primitive names")
    mask = sum(codes[name] for name in requested)

    if isinstance(min_points, (bool, np.bool_)) or isinstance(seed, (bool, np.bool_)):
        raise TypeError("min_points and seed must be integers, not booleans")
    min_points, seed = index(min_points), index(seed)
    if not 10 <= min_points <= np.iinfo(np.int32).max or not 0 <= seed <= np.iinfo(np.uint32).max:
        raise ValueError("min_points must be at least 10 and seed must be uint32")
    labels, kinds, params = detect(
        np.asarray(points, dtype=np.float64, order="C"),
        np.asarray(normals, dtype=np.float64, order="C"), mask, min_points,
        float(epsilon), float(cluster_epsilon), float(normal_angle), float(probability), seed,
    )
    result = []
    for kind, row in zip(kinds, params):
        if kind == 0:
            result.append(PlaneModel(row[:3], float(row[3])))
        elif kind == 1:
            result.append(SphereModel(row[:3], float(row[3])))
        elif kind == 2:
            result.append(CylinderModel(row[:3], row[3:6], float(row[6])))
        elif kind == 3:
            result.append(ConeModel(row[:3], row[3:6], float(row[6])))
        elif kind == 4:
            result.append(TorusModel(row[:3], row[3:6], float(row[6]), float(row[7])))
        else:
            raise RuntimeError("Unexpected RANSAC primitive type")
    return labels, result
