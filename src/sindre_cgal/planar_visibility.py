"""二维原生可见域会话：扇区选择、非正则针状边和排列面。"""

import numpy as np

_METHODS = {"triangular_expansion": 0, "rotational_sweep": 1, "simple_polygon": 2}


def _method(name):
    if not isinstance(name, str) or name not in _METHODS:
        raise ValueError(f"Expected one of {tuple(_METHODS)}")
    return _METHODS[name]


def _point(value):
    q = np.asarray(value, dtype=np.float64, order="C")
    if q.shape != (2,):
        raise ValueError("Expected one XY point")
    return q.reshape(1, 2)


class PlanarVisibilitySession:
    """构建一次精确排列/原生求解器，再重复查询。

    默认正则化，仅返回有面积的视域。regularized=False 还保留
    原生非正则视域的零宽针状边。polygon 输入为 [外环, 孔, ...]。
    """

    def __init__(self, polygon, *, method="triangular_expansion", regularized=True):
        from sindre_cgal import _planar_visibility_state_2

        rings = [np.asarray(r, dtype=np.float64, order="C") for r in polygon]
        self._state = _planar_visibility_state_2.PlanarVisibilitySession(
            rings, np.empty((0, 4)), False, _method(method), bool(regularized),
        )

    @classmethod
    def from_segments(cls, segments, *, method="triangular_expansion", regularized=True):
        """从 (N,4) 线段排列构造会话，允许自触而非横跨的重复边界游走。

        选择查询点处的一个有界面；若使用 simple_polygon，其所选面
        不能有独立内边界环。一个带自触的单边界仍可在该面内查询。
        """
        from sindre_cgal import _planar_visibility_state_2

        state = cls.__new__(cls)
        state._state = _planar_visibility_state_2.PlanarVisibilitySession(
            [], np.asarray(segments, dtype=np.float64, order="C"), True, _method(method), bool(regularized),
        )
        return state

    def query(self, point, *, incoming=None):
        """返回 (逆时针视域外环, 针状线段 (N,2,2))。

        入射边界顶点/边对应多个扇区时，incoming 指定想要的原生入射
        半边源 XY 坐标，选择该半边左侧的有界面。普通域内点不需要它。
        """
        ring, needles = self._state.query(_point(point), np.empty((0, 2)) if incoming is None else _point(incoming))
        return ring, needles.reshape(-1, 2, 2)
