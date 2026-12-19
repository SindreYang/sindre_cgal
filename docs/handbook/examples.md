# 按模块运行示例

选择要做的操作，点「看代码」会直接打开该模块的独立 Python 脚本。示例使用小型、可复现的几何输入，不需要下载模型、打开查看器或准备数据文件。

在仓库根目录执行，例如：

```bash
python -m pip install --only-binary=sindre-cgal sindre-cgal==1.1.0
python docs/examples/mesh/example_mesh_hole_filling.py
```

这个示例从四面体上移除一个面，再查出孔环、补回一面并复核没有剩余边界。每个脚本都检查运行结果，异常会以非零状态退出。以下 **134 个脚本**已在 Linux x86_64 / CPython 3.12 的正式 1.1.0 wheel 下独立运行；这不是 Windows 逐例或所有模式验收声明。

[返回中文手册](index.md) · [CGAL ↔ Python 对照](crosswalk.md)

[三角网格与布尔运算](#group-mesh) | [曲面距离、变形与参数化](#group-surface) | [点云、形状检测与重建](#group-points) | [二维曲线与多边形](#group-planar) | [空间查询、相交与包围体](#group-spatial) | [三角剖分与邻接结构](#group-triangulation) | [体网格、等值面与实体](#group-volume) | [拓扑与组合结构](#group-topology) | [几何数值与坐标](#group-math) | [数据类型与运行工具](#group-support)

<a id="group-mesh"></a>

## 三角网格与布尔运算

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`booleans`](../api/reference.md#sindre_cgal-booleans) | 求两个闭合立方体的交集体积 | [看代码](../examples/mesh/example_booleans.py) |
| [`intersections`](../api/reference.md#sindre_cgal-intersections) | 提取两个三角面的交线 | [看代码](../examples/mesh/example_intersections.py) |
| [`measure`](../api/reference.md#sindre_cgal-measure) | 计算直角三角形的面积 | [看代码](../examples/mesh/example_measure.py) |
| [`mesh_angle_smoothing`](../api/reference.md#sindre_cgal-mesh_angle_smoothing) | 固定网格边界并改善狭长三角形 | [看代码](../examples/mesh/example_mesh_angle_smoothing.py) |
| [`mesh_clipping`](../api/reference.md#sindre_cgal-mesh_clipping) | 在 x 等于四分之一处裁剪并封闭截口 | [看代码](../examples/mesh/example_mesh_clipping.py) |
| [`mesh_hole_filling`](../api/reference.md#sindre_cgal-mesh_hole_filling) | 识别并补回四面体缺失的底面 | [看代码](../examples/mesh/example_mesh_hole_filling.py) |
| [`meshing`](../api/reference.md#sindre_cgal-meshing) | 用目标边长重采样平面网格 | [看代码](../examples/mesh/example_meshing.py) |
| [`repair`](../api/reference.md#sindre_cgal-repair) | 检测并报告三角汤中发生自相交的原始面 | [看代码](../examples/mesh/example_repair.py) |
| [`simplification`](../api/reference.md#sindre_cgal-simplification) | 简化平面网格并保留总面积 | [看代码](../examples/mesh/example_simplification.py) |
| [`slicer`](../api/reference.md#sindre_cgal-slicer) | 提取立方体中间高度的闭合截线 | [看代码](../examples/mesh/example_slicer.py) |
| [`subdivision`](../api/reference.md#sindre_cgal-subdivision) | 一次 Loop 细分把每个三角面分成四个 | [看代码](../examples/mesh/example_subdivision.py) |

<a id="group-surface"></a>

## 曲面距离、变形与参数化

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`deformation`](../api/reference.md#sindre_cgal-deformation) | 移动一个变形控制点而不移动 ROI 之外的点 | [看代码](../examples/surface/example_deformation.py) |
| [`geodesics`](../api/reference.md#sindre_cgal-geodesics) | 求平面网格上的精确测地距离 | [看代码](../examples/surface/example_geodesics.py) |
| [`geodesics_exact_sqrt`](../api/reference.md#sindre_cgal-geodesics_exact_sqrt) | 计算平面三角形两个顶点之间的表面距离 | [看代码](../examples/surface/example_geodesics_exact_sqrt.py) |
| [`intrinsic_geodesics`](../api/reference.md#sindre_cgal-intrinsic_geodesics) | 用内蕴 Delaunay 热法估计平面上的距离 | [看代码](../examples/surface/example_intrinsic_geodesics.py) |
| [`isolines`](../api/reference.md#sindre_cgal-isolines) | 从已有顶点标量提取半高等值线 | [看代码](../examples/surface/example_isolines.py) |
| [`parameterization`](../api/reference.md#sindre_cgal-parameterization) | 把隆起的圆盘拓扑网格展开成 UV | [看代码](../examples/surface/example_parameterization.py) |
| [`segmentation`](../api/reference.md#sindre_cgal-segmentation) | 按面标量区分不连通的两个表面组件 | [看代码](../examples/surface/example_segmentation.py) |
| [`skeletonization`](../api/reference.md#sindre_cgal-skeletonization) | 从闭合长方体提取骨架和原顶点映射 | [看代码](../examples/surface/example_skeletonization.py) |
| [`surface_approximation`](../api/reference.md#sindre_cgal-surface_approximation) | 用一个 VSA 平面代理概括平面网格 | [看代码](../examples/surface/example_surface_approximation.py) |
| [`surface_differentials`](../api/reference.md#sindre_cgal-surface_differentials) | 拟合抛物面的局部主曲率 | [看代码](../examples/surface/example_surface_differentials.py) |
| [`surface_ridges`](../api/reference.md#sindre_cgal-surface_ridges) | 根据解析曲率在抛物柱面上定位脊线 | [看代码](../examples/surface/example_surface_ridges.py) |

<a id="group-points"></a>

## 点云、形状检测与重建

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`alpha_shape`](../api/reference.md#sindre_cgal-alpha_shape) | 取得二维 Alpha 形状并保留孤立顶点的原下标 | [看代码](../examples/points/example_alpha_shape.py) |
| [`alpha_wrapping`](../api/reference.md#sindre_cgal-alpha_wrapping) | 分别包裹两个相隔的二维点簇 | [看代码](../examples/points/example_alpha_wrapping.py) |
| [`fixed_alpha_shape`](../api/reference.md#sindre_cgal-fixed_alpha_shape) | 在固定尺度下取得四面体点集的外表面 | [看代码](../examples/points/example_fixed_alpha_shape.py) |
| [`geometry_classification`](../api/reference.md#sindre_cgal-geometry_classification) | 用邻域特征区分线状点与面状点 | [看代码](../examples/points/example_geometry_classification.py) |
| [`geometry_classification_modes`](../api/reference.md#sindre_cgal-geometry_classification_modes) | 为四面体的每个原始面计算多尺度分类特征 | [看代码](../examples/points/example_geometry_classification_modes.py) |
| [`periodic_alpha_shape`](../api/reference.md#sindre_cgal-periodic_alpha_shape) | 取出单位周期域中 Alpha 形状的跨边界三角形 | [看代码](../examples/points/example_periodic_alpha_shape.py) |
| [`point_generators`](../api/reference.md#sindre_cgal-point_generators) | 用固定种子在球面上生成可重复的点 | [看代码](../examples/points/example_point_generators.py) |
| [`point_geometry`](../api/reference.md#sindre_cgal-point_geometry) | 计算二维凸包并映射回输入点 | [看代码](../examples/points/example_point_geometry.py) |
| [`pointset_scales`](../api/reference.md#sindre_cgal-pointset_scales) | 估计最近邻点间距并和直接计算对照 | [看代码](../examples/points/example_pointset_scales.py) |
| [`reconstruction`](../api/reference.md#sindre_cgal-reconstruction) | 减小点云密度并保留原始采样位置 | [看代码](../examples/points/example_reconstruction.py) |
| [`shape_detection`](../api/reference.md#sindre_cgal-shape_detection) | 从规则点阵中识别平面并验证平面方程 | [看代码](../examples/points/example_shape_detection.py) |
| [`shape_ransac`](../api/reference.md#sindre_cgal-shape_ransac) | 用 RANSAC 拟合带法向的平面点云 | [看代码](../examples/points/example_shape_ransac.py) |
| [`shape_region_modes`](../api/reference.md#sindre_cgal-shape_region_modes) | 用区域增长区分两条互相平行的点带 | [看代码](../examples/points/example_shape_region_modes.py) |
| [`shape_regularization`](../api/reference.md#sindre_cgal-shape_regularization) | 将略有歪斜的闭合轮廓规整为直角 | [看代码](../examples/points/example_shape_regularization.py) |
| [`transport_reconstruction`](../api/reference.md#sindre_cgal-transport_reconstruction) | 用二维最优传输从直线点列重建两端连接 | [看代码](../examples/points/example_transport_reconstruction.py) |

<a id="group-planar"></a>

## 二维曲线与多边形

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`arrangement_history`](../api/reference.md#sindre_cgal-arrangement_history) | 为两条相交线段保留输入曲线与拆分边的对应关系 | [看代码](../examples/planar/example_arrangement_history.py) |
| [`circular_arrangement`](../api/reference.md#sindre_cgal-circular_arrangement) | 用两段半圆弧构成闭合平面布置 | [看代码](../examples/planar/example_circular_arrangement.py) |
| [`circular_intersections`](../api/reference.md#sindre_cgal-circular_intersections) | 判别相切圆的交点及其二重性 | [看代码](../examples/planar/example_circular_intersections.py) |
| [`circular_kernel`](../api/reference.md#sindre_cgal-circular_kernel) | 区分两条共线线段的重合部分与单点相交 | [看代码](../examples/planar/example_circular_kernel.py) |
| [`curved_sweep`](../api/reference.md#sindre_cgal-curved_sweep) | 找出圆弧与水平直线段的切点 | [看代码](../examples/planar/example_curved_sweep.py) |
| [`envelope_2`](../api/reference.md#sindre_cgal-envelope_2) | 从上下两条半圆弧中找出下包络 | [看代码](../examples/planar/example_envelope_2.py) |
| [`planar_mold_casting`](../api/reference.md#sindre_cgal-planar_mold_casting) | 按脱模方向寻找可通过的正方形边 | [看代码](../examples/planar/example_planar_mold_casting.py) |
| [`planar_nef`](../api/reference.md#sindre_cgal-planar_nef) | 保留两个闭区域相切时的公共边 | [看代码](../examples/planar/example_planar_nef.py) |
| [`planar_optimization`](../api/reference.md#sindre_cgal-planar_optimization) | 在矩形边界内寻找面积最大的空矩形 | [看代码](../examples/planar/example_planar_optimization.py) |
| [`planar_point_set`](../api/reference.md#sindre_cgal-planar_point_set) | 按闭合三角范围找回原始点索引 | [看代码](../examples/planar/example_planar_point_set.py) |
| [`planar_polygons`](../api/reference.md#sindre_cgal-planar_polygons) | 对两个重叠平面区域求交集面积 | [看代码](../examples/planar/example_planar_polygons.py) |
| [`planar_segments`](../api/reference.md#sindre_cgal-planar_segments) | 在十字交点和 T 形连接处切分线段 | [看代码](../examples/planar/example_planar_segments.py) |
| [`planar_sets`](../api/reference.md#sindre_cgal-planar_sets) | 判断点在有孔多边形的内、外还是边界 | [看代码](../examples/planar/example_planar_sets.py) |
| [`planar_visibility`](../api/reference.md#sindre_cgal-planar_visibility) | 求矩形中从观察点可见的区域 | [看代码](../examples/planar/example_planar_visibility.py) |
| [`polygon_properties`](../api/reference.md#sindre_cgal-polygon_properties) | 比较起点不同的两个有向多边形环 | [看代码](../examples/planar/example_polygon_properties.py) |
| [`polygon_queries`](../api/reference.md#sindre_cgal-polygon_queries) | 对凹多边形区分内部点、边界点和外部点 | [看代码](../examples/planar/example_polygon_queries.py) |
| [`polylines`](../api/reference.md#sindre_cgal-polylines) | 简化相交折线且保留公共交点 | [看代码](../examples/planar/example_polylines.py) |
| [`rounded_offsets_2`](../api/reference.md#sindre_cgal-rounded_offsets_2) | 对正方形做半径为一的外扩并保留圆弧 | [看代码](../examples/planar/example_rounded_offsets_2.py) |
| [`segment_arrangement`](../api/reference.md#sindre_cgal-segment_arrangement) | 从线段布置中定位交点并找回来源 | [看代码](../examples/planar/example_segment_arrangement.py) |
| [`segment_envelope`](../api/reference.md#sindre_cgal-segment_envelope) | 求交叉线段的下包络及每段来源 | [看代码](../examples/planar/example_segment_envelope.py) |
| [`spanners`](../api/reference.md#sindre_cgal-spanners) | 构建锥形近邻图并读出边的几何长度 | [看代码](../examples/planar/example_spanners.py) |
| [`straight_skeleton_2`](../api/reference.md#sindre_cgal-straight_skeleton_2) | 用直骨架计算正方形向内偏移的轮廓 | [看代码](../examples/planar/example_straight_skeleton_2.py) |
| [`streamlines`](../api/reference.md#sindre_cgal-streamlines) | 从世界坐标中的种子沿均匀向量场追踪流线 | [看代码](../examples/planar/example_streamlines.py) |

<a id="group-spatial"></a>

## 空间查询、相交与包围体

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`box_index`](../api/reference.md#sindre_cgal-box_index) | 用包围盒索引追溯共享边界上的候选盒 | [看代码](../examples/spatial/example_box_index.py) |
| [`box_intersection`](../api/reference.md#sindre_cgal-box_intersection) | 批量区分闭盒接触与半开盒重叠 | [看代码](../examples/spatial/example_box_intersection.py) |
| [`convex_distance`](../api/reference.md#sindre_cgal-convex_distance) | 求一个点到一条线段的精确平方距离 | [看代码](../examples/spatial/example_convex_distance.py) |
| [`convex_hull_3`](../api/reference.md#sindre_cgal-convex_hull_3) | 从含内部点的点集中取出凸包顶点的原始编号 | [看代码](../examples/spatial/example_convex_hull_3.py) |
| [`convex_spherical_intersection`](../api/reference.md#sindre_cgal-convex_spherical_intersection) | 求两个凸球面多边形的八边形交集 | [看代码](../examples/spatial/example_convex_spherical_intersection.py) |
| [`dynamic_hull_3`](../api/reference.md#sindre_cgal-dynamic_hull_3) | 向平面点集插入一点，将凸包更新为四面体 | [看代码](../examples/spatial/example_dynamic_hull_3.py) |
| [`geometry_primitives`](../api/reference.md#sindre_cgal-geometry_primitives) | 计算三维采样点的最小包围球 | [看代码](../examples/spatial/example_geometry_primitives.py) |
| [`halfspace_projection`](../api/reference.md#sindre_cgal-halfspace_projection) | 把查询点投影到二维半空间交集 | [看代码](../examples/spatial/example_halfspace_projection.py) |
| [`interval_index`](../api/reference.md#sindre_cgal-interval_index) | 在区间索引中区分开端点和闭端点 | [看代码](../examples/spatial/example_interval_index.py) |
| [`orthogonal_search`](../api/reference.md#sindre_cgal-orthogonal_search) | 查找半开矩形内所有点的原始行号 | [看代码](../examples/spatial/example_orthogonal_search.py) |
| [`point_distance_bounds`](../api/reference.md#sindre_cgal-point_distance_bounds) | 安全包围不能用单个浮点数精确表达的距离 | [看代码](../examples/spatial/example_point_distance_bounds.py) |
| [`point_metrics`](../api/reference.md#sindre_cgal-point_metrics) | 在同一棵树上查询曼哈顿距离最近点 | [看代码](../examples/spatial/example_point_metrics.py) |
| [`point_orthtree`](../api/reference.md#sindre_cgal-point_orthtree) | 用四叉树给二维样本分配叶节点 | [看代码](../examples/spatial/example_point_orthtree.py) |
| [`projection`](../api/reference.md#sindre_cgal-projection) | 将空间查询点投到目标三角片上 | [看代码](../examples/spatial/example_projection.py) |
| [`spatial`](../api/reference.md#sindre_cgal-spatial) | 用 AABB 树查询最近面和平方距离 | [看代码](../examples/spatial/example_spatial.py) |
| [`spatial_sorting`](../api/reference.md#sindre_cgal-spatial_sorting) | 按希尔伯特顺序排列点以改善邻域相近性 | [看代码](../examples/spatial/example_spatial_sorting.py) |
| [`sphere_envelope`](../api/reference.md#sindre_cgal-sphere_envelope) | 求球体下包络在球心正下方的高度 | [看代码](../examples/spatial/example_sphere_envelope.py) |
| [`spherical_intersections`](../api/reference.md#sindre_cgal-spherical_intersections) | 求两个相交球面的交圆 | [看代码](../examples/spatial/example_spherical_intersections.py) |
| [`spherical_kernel`](../api/reference.md#sindre_cgal-spherical_kernel) | 求圆与其所在平面的交集 | [看代码](../examples/spatial/example_spherical_kernel.py) |
| [`triangle_envelope`](../api/reference.md#sindre_cgal-triangle_envelope) | 计算两个三角面在指定平面位置的上包络高度 | [看代码](../examples/spatial/example_triangle_envelope.py) |

<a id="group-triangulation"></a>

## 三角剖分与邻接结构

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`apollonius`](../api/reference.md#sindre_cgal-apollonius) | 在加性加权近邻图中查询最近圆盘 | [看代码](../examples/triangulation/example_apollonius.py) |
| [`bolza_triangulation`](../api/reference.md#sindre_cgal-bolza_triangulation) | 在属二 Bolza 商曲面上剖分并保留输入点 | [看代码](../examples/triangulation/example_bolza_triangulation.py) |
| [`furthest_delaunay_nd`](../api/reference.md#sindre_cgal-furthest_delaunay_nd) | 剖分四维最远点 Delaunay 并跟踪重复行 | [看代码](../examples/triangulation/example_furthest_delaunay_nd.py) |
| [`hyperbolic_disk`](../api/reference.md#sindre_cgal-hyperbolic_disk) | 区分双曲圆盘中过中心和不过中心的测地线 | [看代码](../examples/triangulation/example_hyperbolic_disk.py) |
| [`hyperbolic_triangulation`](../api/reference.md#sindre_cgal-hyperbolic_triangulation) | 在庞加莱圆盘中建立双曲 Delaunay 三角剖分 | [看代码](../examples/triangulation/example_hyperbolic_triangulation.py) |
| [`interpolation`](../api/reference.md#sindre_cgal-interpolation) | 用二维自然邻居插值重建线性标量场 | [看代码](../examples/triangulation/example_interpolation.py) |
| [`periodic_regular`](../api/reference.md#sindre_cgal-periodic_regular) | 计算周期正则剖分并验证一个周期的覆盖体积 | [看代码](../examples/triangulation/example_periodic_regular.py) |
| [`periodic_triangulation`](../api/reference.md#sindre_cgal-periodic_triangulation) | 读取平铺单元的顶点编号及周期偏移 | [看代码](../examples/triangulation/example_periodic_triangulation.py) |
| [`planar_edge_flip`](../api/reference.md#sindre_cgal-planar_edge_flip) | 翻转正方形三角剖分的内部对角线 | [看代码](../examples/triangulation/example_planar_edge_flip.py) |
| [`segment_delaunay`](../api/reference.md#sindre_cgal-segment_delaunay) | 查询离点最近的线段身体或端点站位 | [看代码](../examples/triangulation/example_segment_delaunay.py) |
| [`spherical_triangulation`](../api/reference.md#sindre_cgal-spherical_triangulation) | 用六个坐标轴端点生成球面 Delaunay 三角剖分 | [看代码](../examples/triangulation/example_spherical_triangulation.py) |
| [`triangulation`](../api/reference.md#sindre_cgal-triangulation) | 在 XY 平面上把正方形和中心点剖分成四个三角形 | [看代码](../examples/triangulation/example_triangulation.py) |
| [`triangulation_3`](../api/reference.md#sindre_cgal-triangulation_3) | 向三维 Delaunay 剖分插入新点并查询最近顶点 | [看代码](../examples/triangulation/example_triangulation_3.py) |
| [`triangulation_nd`](../api/reference.md#sindre_cgal-triangulation_nd) | 在四维空间中识别一个实际只张成平面的点集 | [看代码](../examples/triangulation/example_triangulation_nd.py) |
| [`voronoi_2`](../api/reference.md#sindre_cgal-voronoi_2) | 从三个站点构建 Voronoi 图并查询等距邻居 | [看代码](../examples/triangulation/example_voronoi_2.py) |

<a id="group-volume"></a>

## 体网格、等值面与实体

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`constrained_plc`](../api/reference.md#sindre_cgal-constrained_plc) | 在四边形约束面和一个顶点之间生成四面体 | [看代码](../examples/volume/example_constrained_plc.py) |
| [`constrained_tetrahedralization`](../api/reference.md#sindre_cgal-constrained_tetrahedralization) | 对闭合四面体做约束剖分并核对内部体积 | [看代码](../examples/volume/example_constrained_tetrahedralization.py) |
| [`convex_decomposition`](../api/reference.md#sindre_cgal-convex_decomposition) | 检验凸四面体分解后仍为一个凸件 | [看代码](../examples/volume/example_convex_decomposition.py) |
| [`isosurfacing`](../api/reference.md#sindre_cgal-isosurfacing) | 从规则标量网格提取指定 X 位置的等值面 | [看代码](../examples/volume/example_isosurfacing.py) |
| [`labeled_volume_meshing`](../api/reference.md#sindre_cgal-labeled_volume_meshing) | 从同心球标量场生成带两种材料的体网格 | [看代码](../examples/volume/example_labeled_volume_meshing.py) |
| [`material_interfaces`](../api/reference.md#sindre_cgal-material_interfaces) | 提取两个四面体之间的异材料共享面 | [看代码](../examples/volume/example_material_interfaces.py) |
| [`periodic_volume_meshing`](../api/reference.md#sindre_cgal-periodic_volume_meshing) | 在周期边界上连续网格化一个球形区域 | [看代码](../examples/volume/example_periodic_volume_meshing.py) |
| [`skin_surface`](../api/reference.md#sindre_cgal-skin_surface) | 将一个带权中心变为近似球面网格 | [看代码](../examples/volume/example_skin_surface.py) |
| [`solid_minkowski`](../api/reference.md#sindre_cgal-solid_minkowski) | 计算两个同向四面体的实体闵可夫斯基和 | [看代码](../examples/volume/example_solid_minkowski.py) |
| [`spatial_nef`](../api/reference.md#sindre_cgal-spatial_nef) | 用相反闭半空间表示纯平面并定位查询点 | [看代码](../examples/volume/example_spatial_nef.py) |
| [`tetrahedral_remeshing`](../api/reference.md#sindre_cgal-tetrahedral_remeshing) | 规整体单元方向并保留已标记的四面体体积 | [看代码](../examples/volume/example_tetrahedral_remeshing.py) |
| [`volume_meshing`](../api/reference.md#sindre_cgal-volume_meshing) | 把闭合三角外壳填成正向四面体单元 | [看代码](../examples/volume/example_volume_meshing.py) |

<a id="group-topology"></a>

## 拓扑与组合结构

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`edge_threshold_components`](../api/reference.md#sindre_cgal-edge_threshold_components) | 按显式短边分组而不将重合的独立点合并 | [看代码](../examples/topology/example_edge_threshold_components.py) |
| [`generalized_polygon_gluings`](../api/reference.md#sindre_cgal-generalized_polygon_gluings) | 用同向边配对描述莫比乌斯带 | [看代码](../examples/topology/example_generalized_polygon_gluings.py) |
| [`halfedge_face_join`](../api/reference.md#sindre_cgal-halfedge_face_join) | 沿公共对角线合并两个共面三角形 | [看代码](../examples/topology/example_halfedge_face_join.py) |
| [`hexahedral_complex`](../api/reference.md#sindre_cgal-hexahedral_complex) | 找出邻接六面体的公共面和边界面 | [看代码](../examples/topology/example_hexahedral_complex.py) |
| [`hyperbolic_surface`](../api/reference.md#sindre_cgal-hyperbolic_surface) | 生成属二基本域并为双曲三角网格建立缝合关系 | [看代码](../examples/topology/example_hyperbolic_surface.py) |
| [`mesh_seams`](../api/reference.md#sindre_cgal-mesh_seams) | 在正方形三角网格中沿指定对角线切开缝 | [看代码](../examples/topology/example_mesh_seams.py) |
| [`polygon_gluings`](../api/reference.md#sindre_cgal-polygon_gluings) | 将四边形的两对对边粘合成环面 | [看代码](../examples/topology/example_polygon_gluings.py) |
| [`polygon_mesh_connectivity`](../api/reference.md#sindre_cgal-polygon_mesh_connectivity) | 从两个三角面建立带边界的半边连通关系 | [看代码](../examples/topology/example_polygon_mesh_connectivity.py) |
| [`polyhedral_facet_split`](../api/reference.md#sindre_cgal-polyhedral_facet_split) | 沿对角线将五边形面分为三角形和四边形 | [看代码](../examples/topology/example_polyhedral_facet_split.py) |
| [`spherical_nef`](../api/reference.md#sindre_cgal-spherical_nef) | 区分带边界与不带边界的半球 | [看代码](../examples/topology/example_spherical_nef.py) |
| [`surface_cycle_topology`](../api/reference.md#sindre_cgal-surface_cycle_topology) | 区分环面上的绕行回路和局部三角面回路 | [看代码](../examples/topology/example_surface_cycle_topology.py) |
| [`tetrahedral_complex`](../api/reference.md#sindre_cgal-tetrahedral_complex) | 验证两个四面体的公共面与相互邻接 | [看代码](../examples/topology/example_tetrahedral_complex.py) |

<a id="group-math"></a>

## 几何数值与坐标

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`algebraic_roots`](../api/reference.md#sindre_cgal-algebraic_roots) | 为一元多项式的无理根计算浮点包围区间 | [看代码](../examples/math/example_algebraic_roots.py) |
| [`barycentric_coordinates_3`](../api/reference.md#sindre_cgal-barycentric_coordinates_3) | 用四面体重心权重还原三维点 | [看代码](../examples/math/example_barycentric_coordinates_3.py) |
| [`canonical_hyperplanes`](../api/reference.md#sindre_cgal-canonical_hyperplanes) | 识别经比例缩放仍代表同一几何直线的平面系数 | [看代码](../examples/math/example_canonical_hyperplanes.py) |
| [`geometry_weights`](../api/reference.md#sindre_cgal-geometry_weights) | 求直角三角形的重心面积权重 | [看代码](../examples/math/example_geometry_weights.py) |
| [`high_dimensional_geometry`](../api/reference.md#sindre_cgal-high_dimensional_geometry) | 计算四维 Delaunay 单纯形及其边界邻接 | [看代码](../examples/math/example_high_dimensional_geometry.py) |
| [`kernel_d_predicates`](../api/reference.md#sindre_cgal-kernel_d_predicates) | 在很小的长度尺度上仍精确判别四维单纯形方向 | [看代码](../examples/math/example_kernel_d_predicates.py) |
| [`lattice_volumes`](../api/reference.md#sindre_cgal-lattice_volumes) | 精确计算超出 int64 的有向格点单纯形体积 | [看代码](../examples/math/example_lattice_volumes.py) |
| [`matrix_search`](../api/reference.md#sindre_cgal-matrix_search) | 在各行各列递增的矩阵中查找达到阈值的最小元素 | [看代码](../examples/math/example_matrix_search.py) |
| [`polynomial_algorithms`](../api/reference.md#sindre_cgal-polynomial_algorithms) | 计算两个多项式的首一最大公因子 | [看代码](../examples/math/example_polynomial_algorithms.py) |
| [`polynomial_modes`](../api/reference.md#sindre_cgal-polynomial_modes) | 读取二维多项式的指定系数与总次数 | [看代码](../examples/math/example_polynomial_modes.py) |
| [`quadratic_program`](../api/reference.md#sindre_cgal-quadratic_program) | 用线性约束求一台设备所需的最低非负产量 | [看代码](../examples/math/example_quadratic_program.py) |
| [`simplex_sampling`](../api/reference.md#sindre_cgal-simplex_sampling) | 在三角片内按均匀分布采样并跟踪原始面 | [看代码](../examples/math/example_simplex_sampling.py) |
| [`sorted_pair_sums`](../api/reference.md#sindre_cgal-sorted_pair_sums) | 从两个有序数列中找不小于阈值的最小配对和 | [看代码](../examples/math/example_sorted_pair_sums.py) |

<a id="group-support"></a>

## 数据类型与运行工具

| 模块和调用签名 | 示例做什么 | 脚本 |
| --- | --- | --- |
| [`isolation`](../api/reference.md#sindre_cgal-isolation) | 在隔离进程中并行计算两个三角形面积 | [看代码](../examples/support/example_isolation.py) |
| [`types`](../api/reference.md#sindre_cgal-types) | 以公开类型别名注解顶点和面数组 | [看代码](../examples/support/example_types.py) |
