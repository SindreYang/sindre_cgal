"""CGAL 点、面和线段的区域增长，以及平面拟合统计。"""
from operator import index

import numpy as np

_INT32_MAX = np.iinfo(np.int32).max


def _matrix(values):
    return np.asarray(values, dtype=np.float64, order="C")


def _int(value, name, minimum=1):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer, not bool")
    value = index(value)
    if not minimum <= value <= _INT32_MAX:
        raise ValueError(f"{name} must be in [{minimum}, {_INT32_MAX}]")
    return value


def _ints(values, name, lower=0):
    values = np.asarray(values)
    if values.size and values.dtype.kind not in "iu":
        raise TypeError(f"{name} must contain integer IDs")
    if values.size and (int(values.min()) < lower or int(values.max()) > _INT32_MAX):
        raise ValueError(f"{name} contain IDs outside the int32 range")
    return np.ascontiguousarray(values, dtype=np.int32)


def _seeds(seed_indices):
    seeds = _ints([] if seed_indices is None else seed_indices, "seed_indices")
    if seeds.ndim != 1:
        raise ValueError("seed_indices must be one-dimensional")
    return seeds.reshape(-1, 1), seed_indices is not None


def detect_pointset_regions(
    points, normals, *, primitive, max_distance, neighbors=12, max_angle=20.0,
    min_region_size=10, sort_seeds=True, seed_indices=None, radius_range=None, neighbor_radius=None
):
    """区域增长返回原始点标签与基元参数，未分配点标签为 -1。

    二维支持 'line' (a,b,c) 和 'circle' (中心 x,y,半径)；三维支持
    'plane' (a,b,c,d)、'sphere' (中心 x,y,z,半径) 和 'cylinder'
    (轴上一点 x,y,z,单位轴方向 dx,dy,dz,半径)。线、平面法向及轴方向
    符号不固定。圆、球、柱至少需要 6 个点、邻居及区域点；radius_range
    可约束这三类拟合半径，单位与输入坐标相同。

    sort_seeds=True 用每种基元的原生拟合质量排序，False 按原始点行序。
    seed_indices 可把种子限定为给定原始行号（空列表不启动区域）；
    未列为种子的点仍可加入生长区域。neighbor_radius 目前只适用于
    原有平面检测、不与自选种子同时使用；其他模式用 K 近邻。
    """
    from sindre_cgal import _shape_region_modes

    if not isinstance(sort_seeds, (bool, np.bool_)):
        raise TypeError("sort_seeds must be bool")
    if primitive not in ("line", "circle", "plane", "sphere", "cylinder"):
        raise ValueError("Unsupported region-growing primitive")
    if radius_range is None:
        lo, hi = 0.0, 1e140
    elif primitive in ("circle", "sphere", "cylinder"):
        lo, hi = map(float, radius_range)
    else:
        raise ValueError("radius_range is only for circle, sphere or cylinder")
    if neighbor_radius is not None and (primitive != "plane" or seed_indices is not None):
        raise ValueError("neighbor_radius is only for plane detection without an explicit seed subset")
    p, n = _matrix(points), _matrix(normals)
    floor = {"line": 2, "plane": 3}.get(primitive, 6)
    minimum = _int(min_region_size, "min_region_size", floor)
    k = _int(neighbors, "neighbors", floor)
    if primitive == "plane" and seed_indices is None:
        from sindre_cgal.shape_detection import detect_pointset_planes

        options = {"neighbor_radius": neighbor_radius} if neighbor_radius is not None else {}
        return detect_pointset_planes(
            p, n, max_distance=max_distance, neighbors=k, max_angle=max_angle,
            min_region_size=minimum, sort_seeds=bool(sort_seeds), **options
        )
    seeds, subset = _seeds(seed_indices)
    if primitive in ("line", "circle"):
        detect = _shape_region_modes.point_regions_2
        kind = int(primitive == "circle")
    else:
        detect = _shape_region_modes.point_regions_3
        kind = {"plane": 0, "sphere": 1, "cylinder": 2}[primitive]
    return detect(p, n, kind, k, float(max_distance), float(max_angle), minimum,
                  bool(sort_seeds), seeds, subset, lo, hi)


def get_pointset_plane_fit_statistics(points, normals, *, neighbors=12):
    """返回 (种子质量顺序, 平均距离, 平均法线偏差角)。

    后两项是 CGAL 平面排序器的原生指标，对各局部邻域的最大距离
    和最大法线偏差取平均。单位是输入长度和度；不是全局拟合误差。
    """
    from sindre_cgal import _shape_region_modes

    return _shape_region_modes.plane_fit_statistics(
        _matrix(points), _matrix(normals), _int(neighbors, "neighbors", 3)
    )


def _polygon_mesh(mesh):
    vertices, faces = mesh
    vertices = _matrix(vertices)
    flat = []
    offsets = [0]
    for face in faces:
        ids = _ints(face, "faces")
        if ids.ndim != 1 or ids.size < 3:
            raise ValueError("Every face must be a one-dimensional list of at least three vertex IDs")
        flat.append(ids)
        offsets.append(offsets[-1] + ids.size)
    if offsets[-1] > _INT32_MAX:
        raise ValueError("Face connectivity exceeds int32 capacity")
    flat = np.concatenate(flat) if flat else np.empty(0, dtype=np.int32)
    return vertices, np.asarray(offsets, dtype=np.int32).reshape(-1, 1), flat.reshape(-1, 1)


def _fit_and_sort(fit, sort_by, order):
    if fit not in ("least_squares", "seed"):
        raise ValueError("fit must be 'least_squares' or 'seed'")
    if sort_by not in order:
        raise ValueError(f"sort_by must be one of {tuple(order)}")
    return fit == "seed", order.index(sort_by)


def detect_mesh_planar_regions(mesh, *, max_distance, max_angle=25.0, min_region_size=1,
                               fit="least_squares", sort_by="fit", face_normals=None):
    """按共边邻域增长平面，返回原始面标签和 (a,b,c,d) 单位平面系数。

    mesh=(vertices,faces)；支持三角形和面顶点数可变的简单平面多边形，
    曲面须能按原面顺序插入一致朝向的拓扑。fit='seed' 固定使用种子
    面平面，'least_squares' 随新增面拟合。sort_by 为 fit/area/input。
    face_normals 可逐面传入，供最小二乘增长测试法向，不用于种子平面。
    """
    from sindre_cgal import _shape_region_modes

    seed, order = _fit_and_sort(fit, sort_by, ("input", "fit", "area"))
    v, offsets, flat = _polygon_mesh(mesh)
    normals = np.empty((0, 3)) if face_normals is None else _matrix(face_normals)
    if face_normals is not None and normals.shape != (len(offsets)-1, 3):
        raise ValueError("Expected one 3D face normal per face")
    return _shape_region_modes.mesh_planes(
        v, offsets, flat, normals, float(max_distance), float(max_angle),
        _int(min_region_size, "min_region_size"), seed, order
    )


def get_mesh_region_boundaries(mesh, labels, *, edges=None):
    """返回连接不同区域的原始无向顶点对，按字典序排列。

    labels 逐面，-1 表示未分配；外部也视为 -1，故已分配区域的外边界
    包含在内。edges 可选 (N,2) 已存在的无向顶点对，仅允许这些边进入
    原生 Polyline_graph；None 检查整网格，空列表不检查任何边。
    """
    from sindre_cgal import _shape_region_modes

    v, offsets, flat = _polygon_mesh(mesh)
    regions = _ints(labels, "labels", -1)
    if regions.ndim != 1:
        raise ValueError("labels must be one-dimensional")
    endpoints = _ints([] if edges is None else edges, "edges")
    if endpoints.size == 0:
        endpoints = np.empty((0, 2), dtype=np.int32)
    if endpoints.ndim != 2 or endpoints.shape[1] != 2:
        raise ValueError("edges must be an (N,2) array")
    return _shape_region_modes.mesh_boundary_edges(
        v, offsets, flat, regions.reshape(-1, 1), endpoints, edges is not None
    )


def detect_segmentset_lines(vertices, segments, *, max_distance, max_angle=25.0, min_region_size=1,
                            fit="least_squares", sort_by="fit", seed_indices=None):
    """按共享端点增长线段区域，返回原始段标签与 (a,b,c) 直线。

    vertices 为 (N,2)，segments 为 (M,2) 零基端点号。fit='seed'
    固定使用种子线段的支撑线，'least_squares' 拟合已加入的线段。
    sort_by 为 fit/length/input。只有共享原始端点号的线段是近邻；
    几何交叉而没有共享端点号，不会自动连通。
    """
    from sindre_cgal import _shape_region_modes

    seed, order = _fit_and_sort(fit, sort_by, ("input", "fit", "length"))
    seeds, subset = _seeds(seed_indices)
    ids = _ints(segments, "segments")
    if ids.ndim != 2 or ids.shape[1] != 2:
        raise ValueError("segments must be an (N,2) array")
    return _shape_region_modes.segment_lines(
        _matrix(vertices), ids, float(max_distance), float(max_angle),
        _int(min_region_size, "min_region_size"), seed, order, seeds, subset,
    )
