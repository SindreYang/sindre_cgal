"""CGAL 周期体网格：规范周期坐标、材料和单元整数偏移。"""
from operator import index

import numpy as np


def _grid(values):
    field = np.asarray(values, dtype=np.float64, order="C")
    limit = np.iinfo(np.int32).max
    if field.ndim != 3 or min(field.shape) < 4 or max(field.shape) > limit:
        raise ValueError("Expected (nx,ny,nz) grid with at least four samples per axis")
    nx, ny, nz = field.shape
    return field.reshape(nx, -1), ny, nz


def _sizes(native, cell_size, facet_size, facet_distance):
    def field(value):
        if np.ndim(value) == 0:
            size = float(value)
            return native._SizeField(size), size
        data, ny, nz = _grid(value)
        return native._SizeField(data, ny, nz), float(data.min())

    cell, minimum = field(cell_size)
    facet = cell if facet_size is None else field(facet_size)[0]
    distance = minimum / 10. if facet_distance is None else float(facet_distance)
    return cell, facet, distance


def _arrays(result):
    v, t, to, m, f, fo, p = result
    return v, t, to.reshape(-1, 4, 3), m, f, fo.reshape(-1, 3, 3), p


def _positive_labels(material_labels):
    labels = np.asarray(material_labels, dtype=object)
    if labels.ndim != 1 or not labels.size:
        raise ValueError("Expected nonempty positive material labels")
    result = set()
    for value in labels:
        if isinstance(value, (bool, np.bool_)):
            raise ValueError("Expected material labels as positive int32 values, not booleans")
        try:
            label = index(value)
        except TypeError as exc:
            raise ValueError("Expected material labels as positive int32 values") from exc
        if not 0 < label <= np.iinfo(np.int32).max:
            raise ValueError("Expected material labels as positive int32 values")
        result.add(label)
    return np.array(sorted(result), dtype=np.int32)


class PeriodicVolumeMesher:
    """在长方体基本周期内用原生 CGAL 创建体网格。

    输入以下二选一：周期标量网格，或原生逐点查询的 label_function(point)。
    point 是规范周期内的世界坐标三元组；函数返回声明的正材料编号或空域 0。
    需显式给 material_labels；预期材料没有出现在输出时会报错。
    回调域需在均匀 16³ 的预检中存在可识别分界，以避免原生初始采样无止境。
    标量网格使用周期三线性插值，低于 level 为材料 1，其余为 2 或空域 0。
    box 是两行三维坐标 [下界, 上界]，默认单位立方体；各轴跨度不要求相同。
    """

    def __init__(self, values=None, *, box=None, label_function=None, material_labels=None,
                 level=0.0, mesh_both=True, seed=0):
        from sindre_cgal import _periodic_volume_meshing

        if not isinstance(mesh_both, (bool, np.bool_)):
            raise TypeError("mesh_both must be boolean")
        if (values is None) == (label_function is None):
            raise ValueError("Choose exactly one periodic scalar grid or domain label function")
        cuboid = np.asarray([[0., 0., 0.], [1., 1., 1.]] if box is None else box,
                            dtype=np.float64, order="C")
        if label_function is None:
            if material_labels is not None:
                raise ValueError("material_labels is only used with a domain label function")
            flat, ny, nz = _grid(values)
            labels = np.empty(0, dtype=np.int32)
            callback = None
        else:
            if not callable(label_function):
                raise TypeError("label_function must be callable")
            if not mesh_both or level != 0.0:
                raise ValueError("level and mesh_both apply only to a periodic scalar grid")
            flat, ny, nz = np.empty((0, 0), dtype=np.float64), 0, 0
            labels = _positive_labels(material_labels)

            def callback(point):
                result = label_function(point)
                if isinstance(result, (bool, np.bool_)):
                    raise ValueError("Periodic domain function must return an integer material label")
                return index(result)

        self._native = _periodic_volume_meshing
        self._state = self._native._PeriodicMesher(
            flat, ny, nz, float(level), bool(mesh_both), cuboid, callback, labels, index(seed),
        )

    def generate(self, *, cell_size, facet_size=None, facet_distance=None, facet_angle=25.0,
                 cell_radius_edge_ratio=3.0, max_vertices=100_000):
        """创建体网格快照；尺寸支持标量或周期三线性采样数组。

        长度单位与 box 相同。cell_size / facet_size 网格各轴至少四个样本，
        周期末端不重复提供；facet_distance 为单一正长度。
        返回 (vertices, tetrahedra, cell_offsets, materials, facets, facet_offsets, patches)。
        真实单元坐标为 vertices[tetrahedra]+cell_offsets*(upper-lower)，面同理。
        材料分界面朝低编号指向高编号；对空域的界面朝已网格化材料指向 0。
        """
        cell, facet, distance = _sizes(self._native, cell_size, facet_size, facet_distance)
        return _arrays(self._state.generate(
            cell, facet, distance, float(facet_angle), float(cell_radius_edge_ratio), index(max_vertices),
        ))

    def refine(self, *, cell_size, facet_size=None, facet_distance=None, facet_angle=25.0,
               cell_radius_edge_ratio=3.0, max_vertices=100_000):
        """细化上一次成功保存的一覆盖复形，而不是重新生成。

        保留上次成功结果直到本次完成材料、周期拓扑和预算检查。失败不覆盖
        原状态；返回格式与 generate 一致。优化快照不替换细化输入。
        """
        cell, facet, distance = _sizes(self._native, cell_size, facet_size, facet_distance)
        return _arrays(self._state.refine(
            cell, facet, distance, float(facet_angle), float(cell_radius_edge_ratio), index(max_vertices),
        ))

    def get_mesh(self):
        """读取最近成功生成或细化的网格；返回独立数组。"""
        return _arrays(self._state.get_mesh())

    def optimize(self, method, *, iterations=3, time_limit=5., sliver_bound=None, max_vertices=None):
        """在独立复形副本上运行一项 CGAL 优化，返回 (mesh, status)。

        method 为 lloyd、odt（全局），或 perturb、exude（局部）。
        iterations 约束全局优化，sliver_bound（度）用于局部；time_limit
        以秒计，0 表示由原生判断结束。status 是原生结束条件，不保证质量
        必然提升。候选快照必须保留一覆盖和材料界面；不合格时抛异常，
        不会覆盖原复形，也不会把原结果伪装成优化结果。
        """
        if method not in ("lloyd", "odt", "perturb", "exude"):
            raise ValueError("Unknown periodic mesh optimizer")
        if sliver_bound is not None and method in ("lloyd", "odt"):
            raise ValueError("sliver_bound applies only to periodic perturb or exude")
        bound = (12. if method == "exude" else 0.) if sliver_bound is None else float(sliver_bound)
        budget = 0 if max_vertices is None else index(max_vertices)
        if max_vertices is not None and budget < 64:
            raise ValueError("Invalid periodic optimizer vertex budget")
        mesh, status = self._state.optimize(method, index(iterations), float(time_limit), bound, budget)
        return _arrays(mesh), status


def generate_periodic_volume_mesh(
    values=None, *, level=0.0, cell_size, facet_size=None, facet_distance=None,
    facet_angle=25.0, cell_radius_edge_ratio=3.0, mesh_both=True, max_vertices=100_000, seed=0,
    box=None, label_function=None, material_labels=None,
):
    """生成周期四面体网格；缺省为单位立方体的原标量场入口。

    cell_size 和 facet_size 可以是世界坐标单位的正长度，或周期采样数组。
    其它输入与输出约定见 PeriodicVolumeMesher；不自动执行后处理优化。
    触及预算、未找到期望材料或周期拓扑不能有效导出时抛异常。
    """
    mesher = PeriodicVolumeMesher(values, box=box, label_function=label_function,
                                  material_labels=material_labels, level=level,
                                  mesh_both=mesh_both, seed=seed)
    return mesher.generate(cell_size=cell_size, facet_size=facet_size, facet_distance=facet_distance,
                            facet_angle=facet_angle, cell_radius_edge_ratio=cell_radius_edge_ratio,
                            max_vertices=max_vertices)
