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


class RansacCancelledError(RuntimeError):
    """协作式停止，不包含任何部分检测结果。"""


class RansacCancellation:
    """单进程取消令牌。请求不撤销；需要继续检测时用新令牌。

    CGAL 在线程版本中释放 GIL，另一 Python 线程可请求停止。从下一个
    原生检查点停止，不是立即触发，也不替代隔离进程池的硬超时。
    """

    def __init__(self):
        from . import _shape_ransac

        self._native=_shape_ransac.StopToken()

    @property
    def supports_threaded_cancellation(self):
        """此构建是否可在并行 Python 线程请求检测停止。"""
        from . import _shape_ransac

        return _shape_ransac.threaded_cancellation

    def request_cancel(self):
        """请求检测停止；下一检查点由原生求解器安全清理。"""
        self._native.request()

    def get_status(self):
        """返回请求状态、调用是否活跃、已分配点比例、已到达的检查点数。

        已分配点比例不是计算耗时进度。正常完成也可能小于 1。
        """
        requested,active,fraction,checkpoints=self._native.status()
        return {
            "requested":requested,"active":active,"assigned_fraction":fraction,
            "checkpoints":checkpoints,
        }


def _mask(models):
    codes={"plane":1,"sphere":2,"cylinder":4,"cone":8,"torus":16}
    requested=(models,) if isinstance(models,str) else tuple(models)
    if not requested or any(not isinstance(v,str) or v not in codes for v in requested):
        raise ValueError("Expected one or more supported RANSAC primitive names")
    if len(set(requested))!=len(requested):
        raise ValueError("Repeated RANSAC primitive names")
    return sum(codes[name] for name in requested)


def _integer(value,name,lower,upper):
    if isinstance(value,(bool,np.bool_)):
        raise TypeError("min_points and seed must be integers, not booleans")
    result=index(value)
    if not lower<=result<=upper:
        raise ValueError("min_points must be at least 10 and seed must be uint32")
    return result


def _floats(value):
    return np.asarray(value,dtype=np.float64,order="C")


def _token(value):
    if value is None:
        return None
    if not isinstance(value,RansacCancellation):
        raise TypeError("cancel must be a RansacCancellation token")
    return value._native


def _invoke_native(func,*args):
    from . import _shape_ransac

    try:
        return func(*args)
    except _shape_ransac.Cancelled:
        raise RansacCancelledError("RANSAC detection cancelled") from None


def _format_detection(answer,with_queries):
    labels,kinds,params=answer[:3]
    result=[]
    for kind,row in zip(kinds,params):
        if kind==0:
            result.append(PlaneModel(row[:3],float(row[3])))
        elif kind==1:
            result.append(SphereModel(row[:3],float(row[3])))
        elif kind==2:
            result.append(CylinderModel(row[:3],row[3:6],float(row[6])))
        elif kind==3:
            result.append(ConeModel(row[:3],row[3:6],float(row[6])))
        elif kind==4:
            result.append(TorusModel(row[:3],row[3:6],float(row[6]),float(row[7])))
        else:
            raise RuntimeError("Unexpected RANSAC primitive type")
    return (labels,result,answer[3]) if with_queries else (labels,result)


def detect_pointset_shapes_ransac(
    points,normals,*,epsilon,cluster_epsilon,min_points=10,normal_angle=25.0,
    probability=0.05,models=("plane","sphere","cylinder","cone","torus"),seed=0,
    query_points=None,cancel=None,
):
    """返回 (labels, models)，标签按原始点行序排列，-1 表示未分配。

    points 和 normals 为同形 (N,3)；位置互异、法向不为零，法向无需指定
    正负朝向。模型列表按标签索引，由 PlaneModel、SphereModel 等类型构成。
    epsilon 是 CGAL 候选评分距离，最终全局评分按上游使用 3*epsilon；
    cluster_epsilon 为三维欧氏连通距离。两距离均以原坐标单位输入。
    normal_angle 为法向允许偏差（度）；min_points 至少为 10。
    probability 越小搜索越充分，范围 (0,1)。uint32 种子在相同构建和输入下
    重现检测顺序，不修改调用方数组或其它 CGAL 调用的随机流。

    传入 query_points 可额外返回 (N_query, M) 原生基元距离平方矩阵，
    每列与拟合模型对齐，单位为输入坐标单位的平方。距离查询的是原生
    无限/参数化基元，不是内点边界。查询不参与拟合，不改变分组结果。
    cancel 可选 RansacCancellation；协作停止时报告 RansacCancelledError。
    """
    from . import _shape_ransac

    args=(
        _floats(points),_floats(normals),_mask(models),
        _integer(min_points,"min_points",10,np.iinfo(np.int32).max),
        float(epsilon),float(cluster_epsilon),float(normal_angle),float(probability),
        _integer(seed,"seed",0,np.iinfo(np.uint32).max),
    )
    with_queries=query_points is not None
    if cancel is None and not with_queries:
        return _format_detection(_shape_ransac.detect(*args),False)
    queries=_floats(query_points) if with_queries else np.empty((0,3))
    if cancel is None:
        answer=_shape_ransac.detect_with_queries(*args,queries)
    else:
        answer=_invoke_native(_shape_ransac.detect_controlled,*args,queries,_token(cancel))
    return _format_detection(answer,with_queries)


class PreparedRansac:
    """在固定点云、法向、形状族与种子上复用 CGAL 八叉树。

    第一次需要检测时准备原生索引；之后可更改检测容差、概率及查询点而
    无需重做预处理。最多 25 万点。结果按原行号返回，调用方修改输入
    数组不会改变会话。检测在会话内串行；原生中断后，下一次检测重建。
    此句柄驻留当前进程，隔离池中可使用原有一次性检测入口。
    """

    def __init__(self,points,normals,*,models=("plane","sphere","cylinder","cone","torus"),seed=0):
        from . import _shape_ransac

        self._native=_shape_ransac.Prepared(
            _floats(points),_floats(normals),_mask(models),_integer(seed,"seed",0,np.iinfo(np.uint32).max),
        )

    def detect(self,*,epsilon,cluster_epsilon,min_points=10,normal_angle=25.0,
               probability=0.05,query_points=None,cancel=None):
        """在共享八叉树上运行一轮检测；输出同一次性入口。"""
        with_queries=query_points is not None
        answer=_invoke_native(
            self._native.detect,_integer(min_points,"min_points",10,np.iinfo(np.int32).max),
            float(epsilon),float(cluster_epsilon),float(normal_angle),float(probability),
            _floats(query_points) if with_queries else np.empty((0,3)),_token(cancel),
        )
        return _format_detection(answer,with_queries)

    def get_diagnostics(self):
        """返回是否持有可用索引、原生预处理次数、完成轮数及输入点数。"""
        prepared,builds,completed,count=self._native.diagnostics()
        return {
            "prepared":prepared,"preprocess_runs":builds,
            "completed_runs":completed,"point_count":count,
        }
