# 补充接口：公开转出与原生类型

[Python 签名页](../api/reference.md)列出模块内的定义，不会重复列出导入符号。本页补上 1.1.0 中以同名显式转出的接口，以及圆核、球核直接公开的原生对象。所有示例和调用都使用公开模块；不要从带下划线的扩展模块导入。

例如，`from sindre_cgal.repair import clean_polygon_soup` 是公开路径，尽管实现位于单独的内部模块。类方法保留 `self` 与原生签名中的 `/`（其前的参数按位置传入）。

[返回手册](index.md) · [CGAL ↔ Python 对照](crosswalk.md)

## circular_kernel

| 公开名称与签名 | 说明 |
| --- | --- |
| `Circle2.from_center(arg0: object, arg1: float, /) -> circular_kernel.Circle2` | 原生类的方法或属性 |
| `Circle2.get_extrema(self, arg: int, /) -> tuple[circular_kernel.CircularPoint2, circular_kernel.CircularPoint2]` | 原生类的方法或属性 |
| `CircularArc2.from_circle(arg0: circular_kernel.Circle2, arg1: circular_kernel.CircularPoint2, arg2: circular_kernel.CircularPoint2, /) -> circular_kernel.CircularArc2` | 原生类的方法或属性 |
| `CircularArc2.from_points(arg: object, /) -> circular_kernel.CircularArc2` | 原生类的方法或属性 |
| `CircularArc2.full_circle(arg: circular_kernel.Circle2, /) -> circular_kernel.CircularArc2` | 原生类的方法或属性 |
| `CircularArc2.get_endpoints(self) -> tuple[circular_kernel.CircularPoint2, circular_kernel.CircularPoint2]` | 原生类的方法或属性 |
| `CircularArc2.has_on(self, arg: circular_kernel.CircularPoint2, /) -> bool` | 原生类的方法或属性 |
| `CircularArc2.in_x_range(self, arg: circular_kernel.CircularPoint2, /) -> bool` | 原生类的方法或属性 |
| `CircularArc2.is_x_monotone(self) -> bool` | 原生类的方法或属性 |
| `CircularArc2.is_y_monotone(self) -> bool` | 原生类的方法或属性 |
| `CircularArc2.monotone(self, arg: bool, /) -> list[circular_kernel.CircularArc2]` | 原生类的方法或属性 |
| `CircularArc2.overlaps(self, arg: circular_kernel.CircularArc2, /) -> bool` | 原生类的方法或属性 |
| `CircularArc2.split(self, arg: circular_kernel.CircularPoint2, /) -> tuple[circular_kernel.CircularArc2, circular_kernel.CircularArc2]` | 原生类的方法或属性 |
| `CircularPoint2.compare(self, arg: circular_kernel.CircularPoint2, /) -> int` | 原生类的方法或属性 |
| `CircularPoint2.from_coordinates(arg: object, /) -> circular_kernel.CircularPoint2` | 原生类的方法或属性 |
| `CircularPoint2.get_coordinates(self) -> numpy.ndarray[dtype=float64, shape=(2), order='C']` | 原生类的方法或属性 |
| `Line2.from_points(arg: object, /) -> circular_kernel.Line2` | 原生类的方法或属性 |
| `LineArc2.from_points(arg: object, /) -> circular_kernel.LineArc2` | 原生类的方法或属性 |
| `LineArc2.get_endpoints(self) -> tuple[circular_kernel.CircularPoint2, circular_kernel.CircularPoint2]` | 原生类的方法或属性 |

## geometry_classification

| 公开名称与签名 | 说明 |
| --- | --- |
| `classify_weighted_features(features, weights, effects, *, classes=None)` | 按显式权重和效应分类，返回原始类别 ID 与未校准的原生得分。 |
| `classify_with_graphcut(points, scores, *, neighbors=12, strength=1.0, subdivisions=1, classes=None)` | 用原生图割修整类别标签；要求得分严格正且 XY 有有限非零面积。 |
| `classify_with_local_smoothing(points, scores, *, neighbors=12, classes=None)` | 用原生 K 近邻平均分类得分，返回每点类别；包含本点。 |
| `evaluate_classification(ground_truth, predicted, *, classes=None)` | 返回类别、混淆矩阵、逐类指标和原生汇总指标。 |
| `get_cluster_classification_features(points, cluster_ids, *, point_features=None)` | 返回 (排序后的簇 ID, (C,F) 特征, 列名)，忽略标签 -1。 |
| `get_mesh_classification_features(mesh, *, scales=3, voxel_size=None)` | 返回 (F,K) 原生 CGAL 面特征与 K 个列名；每行对应原始三角面。 |
| `get_pointset_multiscale_features(points, *, scales=3, voxel_size=None)` | 返回 (N,F) 原生 CGAL 多尺度点特征与 F 个列名；保留点行序。 |
| `train_weighted_feature_classifier(features, labels, *, trials=128)` | 监督返回 (类别 ID, 权重, 效应, 训练集平均 IoU)。 |

## geometry_primitives

| 公开名称与签名 | 说明 |
| --- | --- |
| `get_approximate_nd_ellipsoid(points, *, epsilon=0.05)` | 任意 2–16 维原生近似最小包围椭球，返回 (center, quadratic, achieved_epsilon)。 |
| `get_exact_nd_enclosing_annulus(points)` | 1–20 维精确最小环带，返回 (center, inner_radius, outer_radius)。 |
| `get_exact_nd_enclosing_sphere(points)` | 1–32 维原生精确最小包围球；返回 float64 中心、半径和原支撑点行号。 |
| `get_minimum_enclosing_ball_of_balls(centers, radii, *, exact=False)` | 三维球列最小包围球：可选精确根式内部求解，输出仍为 float64。 |
| `get_minimum_enclosing_ball_with_support(points)` | 二维/三维最小包围球及原生支撑点行号；同坐标重复点返回首个行号。 |
| `get_minimum_enclosing_ellipse(points)` | 二维最小包围椭圆，返回 (center, quadratic)，满足 (x-c)Q(x-c)^T <= 1。 |
| `get_minimum_enclosing_parallelogram(points)` | 返回原生最小面积平行四边形的四个有序世界坐标角点。 |
| `get_minimum_enclosing_strip(points)` | 二维最窄条带，返回两行单位法线直线 (a,b,c) 以及世界单位宽度。 |
| `get_rectangular_p_centers(points, p)` | 平面 2/3/4 中心 L∞ 覆盖，返回 (centers, radius)，半径是边长的一半。 |

## repair

| 公开名称与签名 | 说明 |
| --- | --- |
| `clean_polygon_soup(vertices, polygons, *, require_same_orientation=True, duplicate_policy='keep_one')` | 合并精确重合点、清理退化/重复多边形与孤立点。 |
| `duplicate_nonmanifold_vertices(vertices, faces, *, constrained_vertices=None, return_details=False)` | 拆开非流形伞面，保持面行、源绕序及原坐标，默认返回 (顶点, 面)。 |
| `get_mesh_shell_orientations(vertices, faces)` | 返回 (逐面壳 ID, 各闭壳是否朝外)；不是体域有效性判定。 |
| `get_nonmanifold_halfedges(vertices, faces)` | 返回非流形顶点各原生伞面代表入半边的 (源, 目标, 面) 行。 |
| `get_volume_components(vertices, faces, *, respect_orientation=True, check_intersections=False)` | 返回闭合三角网格的 CGAL 体域分类与诊断字典，不改变输入。 |
| `is_nonmanifold_vertex(vertices, faces, vertex)` | 判断原始顶点行是否为非流形顶点；孤立顶点返回 False。 |
| `merge_reversible_mesh_components(vertices, faces, *, max_faces=0)` | 反转方向可兼容的独立分量并缝合，返回新 (顶点, 三角面)。 |
| `orient_mesh_shells(vertices, faces, *, outward=True, nested=False)` | 返回新面索引，不改原始顶点或面行；要求闭合、流形且无自交。 |
| `orient_triangle_soup_from_reference(vertices, faces, reference_vertices, reference_faces, *, reference_is_mesh=False)` | 用最近非退化参考三角形定向每个目标面，返回同一行顺序的面索引。 |
| `orient_triangle_soup_with_duplication(vertices, faces)` | 定向三角面汤，允许复制非流形连接处；返回新顶点、面与逐点来源。 |
| `repair_exact_degenerate_faces(vertices, faces, *, face_indices=None, edge_indices=None)` | 调用原生精确退化修复，返回 (顶点, 三角面, 原生是否完成)。 |
| `reverse_selected_mesh_faces(vertices, faces, face_indices)` | 仅反转包含完整连通分量的面选区，返回保持行号的三角面。 |
| `stitch_mesh_borders(vertices, faces, *, boundary_edge=None, per_component=False)` | 自动缝合端点坐标精确反向匹配的边，返回 (顶点, 面, 缝合边对数)。 |

## spherical_kernel

| 公开名称与签名 | 说明 |
| --- | --- |
| `Circle3.bounded_side(self, arg: spherical_kernel.SphericalPoint3, /) -> int` | 原生类的方法或属性 |
| `Circle3.classify(self, arg: spherical_kernel.Sphere3, /) -> int` | 原生类的方法或属性 |
| `Circle3.from_center(arg0: object, arg1: float, arg2: object, /) -> spherical_kernel.Circle3` | 原生类的方法或属性 |
| `Circle3.get_extrema(self, arg: int, /) -> tuple[spherical_kernel.SphericalPoint3, spherical_kernel.SphericalPoint3]` | 原生类的方法或属性 |
| `Circle3.get_theta_extrema(self, arg: spherical_kernel.Sphere3, /) -> tuple[spherical_kernel.SphericalPoint3, spherical_kernel.SphericalPoint3]` | 原生类的方法或属性 |
| `Circle3.has_on(self, arg: spherical_kernel.SphericalPoint3, /) -> bool` | 原生类的方法或属性 |
| `Circle3.theta_monotone(self, arg: spherical_kernel.Sphere3, /) -> list[spherical_kernel.CircularArc3]` | 原生类的方法或属性 |
| `CircularArc3.from_circle(arg0: spherical_kernel.Circle3, arg1: spherical_kernel.SphericalPoint3, arg2: spherical_kernel.SphericalPoint3, /) -> spherical_kernel.CircularArc3` | 原生类的方法或属性 |
| `CircularArc3.from_points(arg: object, /) -> spherical_kernel.CircularArc3` | 原生类的方法或属性 |
| `CircularArc3.full_circle(arg: spherical_kernel.Circle3, /) -> spherical_kernel.CircularArc3` | 原生类的方法或属性 |
| `CircularArc3.get_circle(self) -> spherical_kernel.Circle3` | 原生类的方法或属性 |
| `CircularArc3.get_endpoints(self) -> tuple[spherical_kernel.SphericalPoint3, spherical_kernel.SphericalPoint3]` | 原生类的方法或属性 |
| `CircularArc3.has_on(self, arg: spherical_kernel.SphericalPoint3, /) -> bool` | 原生类的方法或属性 |
| `CircularArc3.is_theta_monotone(self, arg: spherical_kernel.Sphere3, /) -> bool` | 原生类的方法或属性 |
| `CircularArc3.split(self, arg: spherical_kernel.SphericalPoint3, /) -> tuple[spherical_kernel.CircularArc3, spherical_kernel.CircularArc3]` | 原生类的方法或属性 |
| `CircularArc3.theta_monotone(self, arg: spherical_kernel.Sphere3, /) -> list[spherical_kernel.CircularArc3]` | 原生类的方法或属性 |
| `Plane3.from_equation(arg: object, /) -> spherical_kernel.Plane3` | 原生类的方法或属性 |
| `Sphere3.bounded_side(self, arg: spherical_kernel.SphericalPoint3, /) -> int` | 原生类的方法或属性 |
| `Sphere3.from_center(arg0: object, arg1: float, /) -> spherical_kernel.Sphere3` | 原生类的方法或属性 |
| `Sphere3.has_on(self, arg: spherical_kernel.SphericalPoint3, /) -> bool` | 原生类的方法或属性 |
| `SphericalPoint3.compare(self, arg0: spherical_kernel.SphericalPoint3, arg1: int, /) -> int` | 原生类的方法或属性 |
| `SphericalPoint3.from_coordinates(arg: object, /) -> spherical_kernel.SphericalPoint3` | 原生类的方法或属性 |
| `SphericalPoint3.get_coordinates(self) -> numpy.ndarray[dtype=float64, shape=(3), order='C']` | 原生类的方法或属性 |
