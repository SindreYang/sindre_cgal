# Python API 签名

下列签名由当前发行源码生成。详细参数、拓扑前置条件和异常见链接内的函数文档。

- [sindre_cgal.algebraic_roots](#sindre_cgal-algebraic_roots)
- [sindre_cgal.alpha_shape](#sindre_cgal-alpha_shape)
- [sindre_cgal.alpha_wrapping](#sindre_cgal-alpha_wrapping)
- [sindre_cgal.apollonius](#sindre_cgal-apollonius)
- [sindre_cgal.arrangement_history](#sindre_cgal-arrangement_history)
- [sindre_cgal.barycentric_coordinates_3](#sindre_cgal-barycentric_coordinates_3)
- [sindre_cgal.bolza_triangulation](#sindre_cgal-bolza_triangulation)
- [sindre_cgal.booleans](#sindre_cgal-booleans)
- [sindre_cgal.box_index](#sindre_cgal-box_index)
- [sindre_cgal.box_intersection](#sindre_cgal-box_intersection)
- [sindre_cgal.canonical_hyperplanes](#sindre_cgal-canonical_hyperplanes)
- [sindre_cgal.circular_arrangement](#sindre_cgal-circular_arrangement)
- [sindre_cgal.circular_intersections](#sindre_cgal-circular_intersections)
- [sindre_cgal.circular_kernel](#sindre_cgal-circular_kernel)
- [sindre_cgal.constrained_plc](#sindre_cgal-constrained_plc)
- [sindre_cgal.constrained_tetrahedralization](#sindre_cgal-constrained_tetrahedralization)
- [sindre_cgal.convex_decomposition](#sindre_cgal-convex_decomposition)
- [sindre_cgal.convex_distance](#sindre_cgal-convex_distance)
- [sindre_cgal.convex_hull_3](#sindre_cgal-convex_hull_3)
- [sindre_cgal.convex_spherical_intersection](#sindre_cgal-convex_spherical_intersection)
- [sindre_cgal.curved_sweep](#sindre_cgal-curved_sweep)
- [sindre_cgal.deformation](#sindre_cgal-deformation)
- [sindre_cgal.dynamic_hull_3](#sindre_cgal-dynamic_hull_3)
- [sindre_cgal.edge_threshold_components](#sindre_cgal-edge_threshold_components)
- [sindre_cgal.envelope_2](#sindre_cgal-envelope_2)
- [sindre_cgal.fixed_alpha_shape](#sindre_cgal-fixed_alpha_shape)
- [sindre_cgal.furthest_delaunay_nd](#sindre_cgal-furthest_delaunay_nd)
- [sindre_cgal.generalized_polygon_gluings](#sindre_cgal-generalized_polygon_gluings)
- [sindre_cgal.geodesics](#sindre_cgal-geodesics)
- [sindre_cgal.geodesics_exact_sqrt](#sindre_cgal-geodesics_exact_sqrt)
- [sindre_cgal.geometry_classification](#sindre_cgal-geometry_classification)
- [sindre_cgal.geometry_classification_modes](#sindre_cgal-geometry_classification_modes)
- [sindre_cgal.geometry_primitives](#sindre_cgal-geometry_primitives)
- [sindre_cgal.geometry_weights](#sindre_cgal-geometry_weights)
- [sindre_cgal.halfedge_face_join](#sindre_cgal-halfedge_face_join)
- [sindre_cgal.halfspace_projection](#sindre_cgal-halfspace_projection)
- [sindre_cgal.hexahedral_complex](#sindre_cgal-hexahedral_complex)
- [sindre_cgal.high_dimensional_geometry](#sindre_cgal-high_dimensional_geometry)
- [sindre_cgal.hyperbolic_disk](#sindre_cgal-hyperbolic_disk)
- [sindre_cgal.hyperbolic_surface](#sindre_cgal-hyperbolic_surface)
- [sindre_cgal.hyperbolic_triangulation](#sindre_cgal-hyperbolic_triangulation)
- [sindre_cgal.interpolation](#sindre_cgal-interpolation)
- [sindre_cgal.intersections](#sindre_cgal-intersections)
- [sindre_cgal.interval_index](#sindre_cgal-interval_index)
- [sindre_cgal.intrinsic_geodesics](#sindre_cgal-intrinsic_geodesics)
- [sindre_cgal.isolation](#sindre_cgal-isolation)
- [sindre_cgal.isolines](#sindre_cgal-isolines)
- [sindre_cgal.isosurfacing](#sindre_cgal-isosurfacing)
- [sindre_cgal.kernel_d_predicates](#sindre_cgal-kernel_d_predicates)
- [sindre_cgal.labeled_volume_meshing](#sindre_cgal-labeled_volume_meshing)
- [sindre_cgal.lattice_volumes](#sindre_cgal-lattice_volumes)
- [sindre_cgal.material_interfaces](#sindre_cgal-material_interfaces)
- [sindre_cgal.matrix_search](#sindre_cgal-matrix_search)
- [sindre_cgal.measure](#sindre_cgal-measure)
- [sindre_cgal.mesh_angle_smoothing](#sindre_cgal-mesh_angle_smoothing)
- [sindre_cgal.mesh_clipping](#sindre_cgal-mesh_clipping)
- [sindre_cgal.mesh_hole_filling](#sindre_cgal-mesh_hole_filling)
- [sindre_cgal.mesh_seams](#sindre_cgal-mesh_seams)
- [sindre_cgal.meshing](#sindre_cgal-meshing)
- [sindre_cgal.orthogonal_search](#sindre_cgal-orthogonal_search)
- [sindre_cgal.parameterization](#sindre_cgal-parameterization)
- [sindre_cgal.periodic_alpha_shape](#sindre_cgal-periodic_alpha_shape)
- [sindre_cgal.periodic_regular](#sindre_cgal-periodic_regular)
- [sindre_cgal.periodic_triangulation](#sindre_cgal-periodic_triangulation)
- [sindre_cgal.periodic_volume_meshing](#sindre_cgal-periodic_volume_meshing)
- [sindre_cgal.planar_edge_flip](#sindre_cgal-planar_edge_flip)
- [sindre_cgal.planar_mold_casting](#sindre_cgal-planar_mold_casting)
- [sindre_cgal.planar_nef](#sindre_cgal-planar_nef)
- [sindre_cgal.planar_optimization](#sindre_cgal-planar_optimization)
- [sindre_cgal.planar_point_set](#sindre_cgal-planar_point_set)
- [sindre_cgal.planar_polygons](#sindre_cgal-planar_polygons)
- [sindre_cgal.planar_segments](#sindre_cgal-planar_segments)
- [sindre_cgal.planar_sets](#sindre_cgal-planar_sets)
- [sindre_cgal.planar_visibility](#sindre_cgal-planar_visibility)
- [sindre_cgal.point_distance_bounds](#sindre_cgal-point_distance_bounds)
- [sindre_cgal.point_generators](#sindre_cgal-point_generators)
- [sindre_cgal.point_geometry](#sindre_cgal-point_geometry)
- [sindre_cgal.point_metrics](#sindre_cgal-point_metrics)
- [sindre_cgal.point_orthtree](#sindre_cgal-point_orthtree)
- [sindre_cgal.pointset_scales](#sindre_cgal-pointset_scales)
- [sindre_cgal.polygon_gluings](#sindre_cgal-polygon_gluings)
- [sindre_cgal.polygon_mesh_connectivity](#sindre_cgal-polygon_mesh_connectivity)
- [sindre_cgal.polygon_properties](#sindre_cgal-polygon_properties)
- [sindre_cgal.polygon_queries](#sindre_cgal-polygon_queries)
- [sindre_cgal.polyhedral_facet_split](#sindre_cgal-polyhedral_facet_split)
- [sindre_cgal.polylines](#sindre_cgal-polylines)
- [sindre_cgal.polynomial_algorithms](#sindre_cgal-polynomial_algorithms)
- [sindre_cgal.polynomial_modes](#sindre_cgal-polynomial_modes)
- [sindre_cgal.projection](#sindre_cgal-projection)
- [sindre_cgal.quadratic_program](#sindre_cgal-quadratic_program)
- [sindre_cgal.reconstruction](#sindre_cgal-reconstruction)
- [sindre_cgal.repair](#sindre_cgal-repair)
- [sindre_cgal.rounded_offsets_2](#sindre_cgal-rounded_offsets_2)
- [sindre_cgal.segment_arrangement](#sindre_cgal-segment_arrangement)
- [sindre_cgal.segment_delaunay](#sindre_cgal-segment_delaunay)
- [sindre_cgal.segment_envelope](#sindre_cgal-segment_envelope)
- [sindre_cgal.segmentation](#sindre_cgal-segmentation)
- [sindre_cgal.shape_detection](#sindre_cgal-shape_detection)
- [sindre_cgal.shape_ransac](#sindre_cgal-shape_ransac)
- [sindre_cgal.shape_region_modes](#sindre_cgal-shape_region_modes)
- [sindre_cgal.shape_regularization](#sindre_cgal-shape_regularization)
- [sindre_cgal.simplex_sampling](#sindre_cgal-simplex_sampling)
- [sindre_cgal.simplification](#sindre_cgal-simplification)
- [sindre_cgal.skeletonization](#sindre_cgal-skeletonization)
- [sindre_cgal.skin_surface](#sindre_cgal-skin_surface)
- [sindre_cgal.slicer](#sindre_cgal-slicer)
- [sindre_cgal.solid_minkowski](#sindre_cgal-solid_minkowski)
- [sindre_cgal.sorted_pair_sums](#sindre_cgal-sorted_pair_sums)
- [sindre_cgal.spanners](#sindre_cgal-spanners)
- [sindre_cgal.spatial](#sindre_cgal-spatial)
- [sindre_cgal.spatial_nef](#sindre_cgal-spatial_nef)
- [sindre_cgal.spatial_sorting](#sindre_cgal-spatial_sorting)
- [sindre_cgal.sphere_envelope](#sindre_cgal-sphere_envelope)
- [sindre_cgal.spherical_intersections](#sindre_cgal-spherical_intersections)
- [sindre_cgal.spherical_kernel](#sindre_cgal-spherical_kernel)
- [sindre_cgal.spherical_nef](#sindre_cgal-spherical_nef)
- [sindre_cgal.spherical_triangulation](#sindre_cgal-spherical_triangulation)
- [sindre_cgal.straight_skeleton_2](#sindre_cgal-straight_skeleton_2)
- [sindre_cgal.streamlines](#sindre_cgal-streamlines)
- [sindre_cgal.subdivision](#sindre_cgal-subdivision)
- [sindre_cgal.surface_approximation](#sindre_cgal-surface_approximation)
- [sindre_cgal.surface_cycle_topology](#sindre_cgal-surface_cycle_topology)
- [sindre_cgal.surface_differentials](#sindre_cgal-surface_differentials)
- [sindre_cgal.surface_ridges](#sindre_cgal-surface_ridges)
- [sindre_cgal.tetrahedral_complex](#sindre_cgal-tetrahedral_complex)
- [sindre_cgal.tetrahedral_remeshing](#sindre_cgal-tetrahedral_remeshing)
- [sindre_cgal.transport_reconstruction](#sindre_cgal-transport_reconstruction)
- [sindre_cgal.triangle_envelope](#sindre_cgal-triangle_envelope)
- [sindre_cgal.triangulation](#sindre_cgal-triangulation)
- [sindre_cgal.triangulation_3](#sindre_cgal-triangulation_3)
- [sindre_cgal.triangulation_nd](#sindre_cgal-triangulation_nd)
- [sindre_cgal.types](#sindre_cgal-types)
- [sindre_cgal.volume_meshing](#sindre_cgal-volume_meshing)
- [sindre_cgal.voronoi_2](#sindre_cgal-voronoi_2)

<a id="sindre_cgal-algebraic_roots"></a>

## sindre_cgal.algebraic_roots

[源码与参数说明](../../src/sindre_cgal/algebraic_roots.py)

- `get_real_root_intervals(coefficients)` 返回按实根严格升序排列的 (bounds, multiplicities)。
- 类 `AlgebraicRoot` 持久化精确实根对象；近似接口返回有理闭区间，从不以浮点中点做判号。
  - `__init__(self, handle)`
  - `from_index(cls, coefficients, root_index)` 按从小到大的不重复实根排序构造；索引从 0 开始。
  - `from_interval(cls, coefficients, lower, upper)` 从严格隔离开区间构造。端点不得为根，重根只算一个。
  - `compare(self, other)` 按精确根顺序返回 -1、0 或 +1，包括由不同多项式定义的同一个根。
  - `get_approximation(self, bits=53, *, relative=False)` 用绝对或相对二进制精度精确约束根，返回 (Fraction, Fraction)。
  - `isolate_against(self, coefficients)` 隔离当前根且排除另一个非零多项式中所有不同的实根。
  - `get_rational_between(self, larger)` 返回两个严格升序代数根之间的一个精确有理数。
  - `get_polynomial(self)` 取 CGAL 原生定义多项式的精确系数，按常数项向上排列。
  - `sign_at(self, coefficients)` 精确判断指定一元多项式在当前根上的符号。
  - `is_zero_at(self, coefficients)` 判定当前代数根是否也是给定多项式的根。
- `get_real_root_count(coefficients)` 使用原生计数器返回不同的实根数。零多项式报错。
- 类 `AlgebraicPoint2` CGAL 的实二元代数点，不将代数值降级成 float64。
  - `__init__(self, handle)`
  - `from_coordinates(cls, x, y)` 将两个独立精确代数实根合成为一个原生代数点。
  - `get_coordinate(self, axis)` 返回 x 或 y 的精确代数实根，可以独立求隔离区间或判号。
  - `get_coordinate_polynomial(self, axis)` 返回指定坐标在 CGAL 表示中的平方自由定义多项式。
  - `get_approximation(self, bits=53)` 绝对二进制精度的 x 和 y 两个有理保守区间。
  - `compare(self, other)` 按原生字典序精确排序，返回 -1、0 或 +1。
  - `sign_at(self, coefficients)` 精确判断 {(x次数,y次数):系数} 多项式在本点的符号。
  - `is_zero_at(self, coefficients)` 在本代数点验证二元多项式为零。
- `solve_algebraic_points(first, second)` 原生求解二元有限交点，返回 (AlgebraicPoint2, 原生重数) 的列表。

<a id="sindre_cgal-alpha_shape"></a>

## sindre_cgal.alpha_shape

[源码与参数说明](../../src/sindre_cgal/alpha_shape.py)

- 类 `AlphaClassification` CGAL 原生四种 Alpha 单纯形分类。
- 类 `AlphaTriangulation2D` 保存能被二维 Alpha Shape 接收的原生 Delaunay/正则三角剖分。
  - `__init__(self, points, *, weights=None)`
  - `get_triangulation(self)` 返回原始点行号表示的有限三角面，不修改原生剖分。
- 类 `AlphaShape2D` 为 (N,2) 点集建立 Alpha Shape，可选同长度的有限幂权重。
  - `__init__(self, points, *, weights=None)`
  - `rebuild(self, points, *, weights=None)` 用原生 make_alpha_shape 整体重建；重建失败时保留现有状态。
  - `get_triangulation(self)` 返回支撑剖分的有限三角面，可用于选择原生查询实体。
  - `classify_points(self, points, alpha, *, regularized=False)` 按 CGAL 四类枚举批量分类二维查询点。
  - `classify_simplices(self, vertices, alpha, *, regularized=False)` 分类原剖分的点、边或面；每行是同一维数的原始输入顶点号。
  - `get_spectrum_entry(self, alpha, *, method='lower_bound')` 精确比较临界值，返回其非负谱编号和 float64 预览；未找到则 None。
  - `from_triangulation(cls, triangulation)` 从同型原生剖分快照生成整个 Alpha 谱，不重新插入源坐标。
  - `get_hidden_vertices(self)` 返回未进入正则三角剖分的原始点行号；非加权时为空。
  - `get_shape(self, alpha, *, regularized=True)` 返回 (faces, boundary_edges, singular_edges, isolated_vertices)。
  - `get_critical_alphas(self)` 返回原生 Alpha 谱的 float64 近似值，用于选取尺度。
- 类 `AlphaShape3D` 为非共面的 (N,3) 点集建立可复用的三维 Alpha Shape。
  - `__init__(self, points, *, weights=None)`
  - `get_hidden_vertices(self)` 返回被其他权重点遮蔽而未进入剖分的输入行号；非加权为空。
  - `get_shape(self, alpha, *, regularized=True)` 返回体四面体、朝外边界面、奇异面、奇异边和孤立点索引。
  - `get_critical_alphas(self)` 返回原生 Alpha 谱的 float64 近似值，用于选取尺度。
  - `classify_points(self, points, alpha)` 按原生四类枚举分类三维查询点。
  - `classify_simplices(self, vertices, alpha)` 按原生四类枚举分类原始有限顶点、边、面或四面体。
  - `get_filtration(self)` 返回 (单纯形, alpha)；精确阈值相同的事件先返回低维单纯形。
  - `get_status_intervals(self, vertices)` 返回边或面的三条临界值及 (Gabriel, 在凸包上) 标志。

<a id="sindre_cgal-alpha_wrapping"></a>

## sindre_cgal.alpha_wrapping

[源码与参数说明](../../src/sindre_cgal/alpha_wrapping.py)

- `alpha_wrap_2d(primitives, *, alpha, offset, cavity_points=None, allow_nonmanifold=False, keep_inner_components=False)` 包围二维点集、线段汤或三角形汤，返回 [[外环, 孔, ...], ...]。

<a id="sindre_cgal-apollonius"></a>

## sindre_cgal.apollonius

[源码与参数说明](../../src/sindre_cgal/apollonius.py)

- 类 `ApolloniusGraph2` 构建二维加性有权站点的可复用 Apollonius 图。
  - `__init__(self, sites)`
  - `get_nearest(self, queries)` 输入 Mx2 查询点，返回长度 M 的 int32 原站点行号；空图返回 -1。
  - `get_edges(self)` 返回 CGAL 对偶图中排序去重的无向可见站点边，形状 (E, 2)。
  - `get_visible_indices(self)` 返回排序后的可见站点代表行号。
  - `get_hidden_indices(self)` 返回其余行号，包含几何隐藏站点与重复输入。
  - `get_hidden_parents(self)` 返回 (隐藏原站点, 原生存放它的可见站点) 映射；不把重复输入当作几何隐藏。
  - `get_dual_faces(self)` 返回 (有限面三个原站点, 原生对偶圆心 x/y 与有符号权重)。
  - `is_valid(self)` 执行 CGAL 原生 Apollonius 图几何与拓扑有效性检查。
  - `get_voronoi_topology(self)` 把当前原生 Apollonius 图直接交给 CGAL 加性权 Voronoi 适配器。

<a id="sindre_cgal-arrangement_history"></a>

## sindre_cgal.arrangement_history

[源码与参数说明](../../src/sindre_cgal/arrangement_history.py)

- 类 `ArrangementHistoryGeometry` 当前排列快照，拓扑索引在编辑后需要重新读取。
- 类 `ArrangementCurveHistory` 原曲线与当前无向边之间的双向 CSR。
- 类 `ArrangementOverlay` 叠加结果以及叠加时刻结果与左右输入的拓扑关系。
- 类 `ArrangementHistory2` 原生 CGAL 可编辑二维排列，支持线段、射线、直线及独立点。
  - `__init__(self, curves=(), *, points=())`
  - `insert_curves(self, curves)` 插入 (N,5) 曲线 (种类, x0, y0, x1, y1)，返回原曲线 ID。
  - `insert_points(self, points)` 插入 (N,2) 点，落在边内时切开原有边，否则可创建孤立点。
  - `remove_curve(self, curve_id)` 移除原曲线，保留共享边和显式插入的点，合并兼容的相邻边。
  - `get_geometry(self)` 导出有限顶点、无向边几何、半边拓扑和各面的无界标记。
  - `get_history(self)` 查询边→原曲线及原曲线→诱导边两份 CSR，原曲线按 ID 升序。
  - `locate(self, xy)` 定位 (N,2) 点，返回 (维数, 索引)，维数 0/1/2 为点/无向边/面。
  - `overlay(self, other)` 返回原生叠加结果，两个输入不变。
  - `is_valid(self)` 检查原生 CGAL 排列的嵌入和拓扑有效性。

<a id="sindre_cgal-barycentric_coordinates_3"></a>

## sindre_cgal.barycentric_coordinates_3

[源码与参数说明](../../src/sindre_cgal/barycentric_coordinates_3.py)

- `get_tetrahedron_barycentric_coordinates(tetrahedron, queries)` 对 (4,3) 非共面顶点及 (Q,3) 查询返回 (Q,4) 浮点权重。
- `get_polyhedron_barycentric_coordinates(mesh, queries, *, method='mean_value', policy='fast', extrapolate=False)` 返回 (Q,N) 权重，每列对应闭合三角笼的一个原始顶点。
- `get_polyhedron_boundary_coordinates(mesh, queries)` 返回闭合凸三角笼的 (位置分类, 原生边界权重)。

<a id="sindre_cgal-bolza_triangulation"></a>

## sindre_cgal.bolza_triangulation

[源码与参数说明](../../src/sindre_cgal/bolza_triangulation.py)

- 类 `BolzaTriangulation` 基本八边形内的顶点、闭合商曲面拓扑，以及每面的局部圆盘坐标。
- `get_bolza_delaunay(points)` 计算固定 Bolza 曲面上的周期剖分，使用原生 CGAL CORE 模块。
- 类 `BolzaDelaunay2D` 保持同一原生 Bolza 周期剖分，以冻结的快照面号进行查询。
  - `__init__(self, points)`
  - `get_topology(self)` 与批量接口同格式，面号仅属于这个持久剖分。
  - `is_valid(self)` 原生 Bolza 周期剖分有效性。
  - `locate(self, point)` 在基本八边形内定位并返回商曲面面号、角或对边号及站点号。
  - `get_conflicts(self, point)` 原生冲突面行号，读查询不改变剖分。
  - `get_dual_face(self, face)` 返回对应局部图幅中的原生双曲 Voronoi 对偶点。
  - `get_dual_edge(self, face, side)` 保留原生有限对偶弧的解析支撑；邻对偶点转回当前图幅。

<a id="sindre_cgal-booleans"></a>

## sindre_cgal.booleans

[源码与参数说明](../../src/sindre_cgal/booleans.py)

- `boolean_union_mesh_mesh(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesNumpy` Boolean union of two meshes.
- `boolean_difference_mesh_mesh(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesNumpy` Boolean difference of two meshes.
- `boolean_intersection_mesh_mesh(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesNumpy` Boolean intersection of two meshes.
- `split_mesh_mesh(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesNumpy` Split one mesh with another.
- `boolean_union_mesh_mesh_with_edges(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesEdgesNumpy` Boolean union returning (V, F, E) where E lists vertex-index pairs of intersection-curve edges.
- `boolean_difference_mesh_mesh_with_edges(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesEdgesNumpy` Boolean difference returning (V, F, E). See `boolean_union_mesh_mesh_with_edges`.
- `boolean_intersection_mesh_mesh_with_edges(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesEdgesNumpy` Boolean intersection returning (V, F, E). See `boolean_union_mesh_mesh_with_edges`.
- `boolean_union_mesh_mesh_with_face_source(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesSourceNumpy` Boolean union returning (V, F, S) where S[i] = [mesh_id, face_id] of the input face that produced output face i.
- `boolean_difference_mesh_mesh_with_face_source(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesSourceNumpy` Boolean difference returning (V, F, S). See `boolean_union_mesh_mesh_with_face_source`.
- `boolean_intersection_mesh_mesh_with_face_source(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesSourceNumpy` Boolean intersection returning (V, F, S). See `boolean_union_mesh_mesh_with_face_source`.
- `boolean_chain(meshes: Iterable[VerticesFaces], operations: Iterable[Literal['union', 'difference', 'intersection', 'xor']], hybrid: bool=False) -> VerticesFacesNumpy` Run a chain of boolean operations entirely in C++ without round-tripping intermediates.
- `boolean_chain_with_face_source(meshes: Iterable[VerticesFaces], operations: Iterable[Literal['union', 'difference', 'intersection']], hybrid: bool=False) -> VerticesFacesSourceNumpy` Boolean chain that also tracks, for every output face, which input mesh
- `split_by_source(V: np.ndarray, F: np.ndarray, S: np.ndarray) -> dict[int, tuple[np.ndarray, np.ndarray]]` Split a face-source-tagged boolean result into one mesh per source.
- `boolean_difference_mesh_meshes(A: VerticesFaces, Bs: Iterable[VerticesFaces]) -> VerticesFacesNumpy` Subtract many meshes from A in a single corefinement.
- `corefine_meshes(A: VerticesFaces, B: VerticesFaces) -> tuple[VerticesFacesNumpy, VerticesFacesNumpy]` 沿两份三角网格的相交处共同细化，不裁掉或封闭任一表面。
- `boolean_mesh_mesh_multi(A: VerticesFaces, B: VerticesFaces, *, operations: Iterable[str]) -> dict[str, VerticesFacesNumpy | None]` 一次共细化计算所选网格布尔运算，不修改输入数组。
- `corefine_mesh_constraints(A, B, *, first_edges=None, second_edges=None, refine='both')` 原生共细化两份三角网格，返回各自 (vertices, faces, constrained_edges)。
- `boolean_mesh_mesh_soup(A, B, *, operations=('union', 'intersection', 'difference', 'reverse_difference'))` 一次原生共细化返回所选的布尔结果及流形状态。

<a id="sindre_cgal-box_index"></a>

## sindre_cgal.box_index

[源码与参数说明](../../src/sindre_cgal/box_index.py)

- 类 `BoxIndex` 静态 2D/3D/4D 包围盒分层线段树，用于多次点包含查询。
  - `__init__(self, boxes, *, topology='closed')`
  - `get_containing(self, points)` 返回 int32 的 (offsets, box_ids)，用 offsets 切分每个点的命中盒。

<a id="sindre_cgal-box_intersection"></a>

## sindre_cgal.box_intersection

[源码与参数说明](../../src/sindre_cgal/box_intersection.py)

- `get_box_overlap_pairs(boxes, other=None, *, topology='closed')` 返回重叠盒对的原始行号，按字典序排列且无重复。

<a id="sindre_cgal-canonical_hyperplanes"></a>

## sindre_cgal.canonical_hyperplanes

[源码与参数说明](../../src/sindre_cgal/canonical_hyperplanes.py)

- `get_hyperplane_keys(coefficients, *, oriented=False)` 将 Nx3 / Nx4 的隐式直线/平面系数化为本原大整数系数。

<a id="sindre_cgal-circular_arrangement"></a>

## sindre_cgal.circular_arrangement

[源码与参数说明](../../src/sindre_cgal/circular_arrangement.py)

- 类 `CircularArrangementGeometry` 有向半边、圆弧几何与来源数组。
- 类 `CircularArrangement2` 构造混合线段和圆弧的排列，不对圆弧采样。
  - `__init__(self, segments=None, arcs=None)`
  - `get_geometry(self)` 返回有限顶点、完整半边连通、按无向边编号的曲线种类和来源。
  - `locate(self, xy)` 返回 (cells,offsets,source_ids)，cells 行为 (维数,编号)。

<a id="sindre_cgal-circular_intersections"></a>

## sindre_cgal.circular_intersections

[源码与参数说明](../../src/sindre_cgal/circular_intersections.py)

- `intersect_circles(first, second)` 返回 (points, multiplicities, coincident)，圆为 (cx, cy, radius)。
- `intersect_line_circle(line, circle)` 返回 (points, multiplicities)；两点 (2,2) 定义无限直线，不裁到线段。
- `intersect_circular_arcs(first, second)` 返回 (points, multiplicities, overlapping_arcs)。

<a id="sindre_cgal-circular_kernel"></a>

## sindre_cgal.circular_kernel

[源码与参数说明](../../src/sindre_cgal/circular_kernel.py)

- `intersect(first, second)` 对支持的有界线段或圆弧组合求交，返回 (kind, exact_geometry, multiplicity)。
- `get_monotone_arcs(arc, *, both_axes=False)` 沿原生 x 极值切分弧；both_axes=True 再把 y 极值纳入。
- `compare_y_at_x(point, arc)` 给定 x 时点低于、等于或高于原生 x 单调弧。
- `compare_y_to_right(first, second, intersection_point)` 在同一精确交点正右侧比较两条 x 单调弧的局部高度。

<a id="sindre_cgal-constrained_plc"></a>

## sindre_cgal.constrained_plc

[源码与参数说明](../../src/sindre_cgal/constrained_plc.py)

- 类 `PLCFacets` 原生约束子三角片及其约束号和调用方标签。
- 类 `ConstrainedPLC` 接受不必闭合的真正多边形汤，可让共享标签的共面片形成同一约束。
  - `__init__(self, points, polygons, *, patch_ids=None, kernel='inexact')`
  - `get_vertices(self)` 返回 (XYZ, 原始输入行号)；原生 Steiner 新点的原编号为 -1。
  - `get_cells(self)` 返回所有有限四面体，未标注为实体内外。
  - `get_constrained_facets(self)` 遍历原生约束三角片，同时返回约束序号和调用方标签。
  - `get_constrained_facet_count(self)` 返回原生约束三角片数量，不必先获取三角面数组。
  - `get_facet_constraint(self, cell, opposite)` 在已保存的剖分上查询胞元一侧，返回 (是否受约束, 约束号, 标签)。
  - `is_valid(self)` 检查底层 CGAL 剖分与原生约束数据是否有效。
  - `is_conforming(self)` 检查原生约束是否符合共形条件。

<a id="sindre_cgal-constrained_tetrahedralization"></a>

## sindre_cgal.constrained_tetrahedralization

[源码与参数说明](../../src/sindre_cgal/constrained_tetrahedralization.py)

- `get_constrained_tetrahedralization(mesh)` 返回 CGAL 三维 PLC 共形约束剖分及原始面、点追溯。

<a id="sindre_cgal-convex_decomposition"></a>

## sindre_cgal.convex_decomposition

[源码与参数说明](../../src/sindre_cgal/convex_decomposition.py)

- `decompose_convex_pieces(mesh)` 将一个封闭的有向三角壳分解为凸体列表，每项为 (vertices, faces)。
- `approximate_convex_cover(mesh, *, max_parts=16, max_depth=10, refit=True, max_voxels=1000000, volume_error=0.01, split='concavity')` 原生 CGAL 体素近似凸覆盖，返回独立的 (vertices, faces) 凸块。

<a id="sindre_cgal-convex_distance"></a>

## sindre_cgal.convex_distance

[源码与参数说明](../../src/sindre_cgal/convex_distance.py)

- 类 `ConvexHullDistance` 保存两组同维点，允许为空。查询为空的凸包时不构造伪见证点。
  - `__init__(self, left=None, right=None)`
  - `set_points(self, left, right)` 一次替换双方；可改变维度或将任何一侧清空（None）。
  - `set_left(self, points)` 替换左侧，保持右侧。
  - `set_right(self, points)` 替换右侧，保持左侧。
  - `insert_left(self, points)` 追加一个点或一组点到左侧。
  - `insert_right(self, points)` 追加一个点或一组点到右侧。
  - `get_diagnostics(self)` 返回有效性、维数和点数；两侧皆空时 ambient_dimension=-1。
  - `get_exact_result(self)` 空凸包返回 None；否则返回精确平方距离、齐次见证、两侧支撑下标。
- `get_exact_convex_hull_distance(left, right)` 一步取精确凸包平方距离和见证。非精确默认 API 保持原状。

<a id="sindre_cgal-convex_hull_3"></a>

## sindre_cgal.convex_hull_3

[源码与参数说明](../../src/sindre_cgal/convex_hull_3.py)

- 类 `ConvexHull3` 类别、原始输入顶点编号及引用这些编号位置的局部三角面。
- `get_convex_hull_3(points, *, method='mesh')` 计算原生三维凸包的低维或全维结果。
- `get_convex_hull_vertex_indices(points)` 使用原生属性图适配器返回输入极值顶点编号，不承诺顺序。
- `get_extreme_point_indices(points, directions)` 每个非零方向返回点集上原生极值点原行号，并列不保证选哪一点。
- `get_extreme_vertex_indices(points, faces, directions)` 在闭合、朝外的凸面图上按非零方向直接查询原生极值顶点。
- `is_strongly_convex_surface(points, faces)` 判断连通、无孔三角闭壳是否满足原生三维强凸性。
- `convex_hulls_intersect(left, right, *, left_faces=None, right_faces=None)` 判断两个闭凸集是否相交，相切算相交。
- 类 `ConvexHullHierarchy` 可复用的原生三维凸包层级，输入必须张成体积。
  - `__init__(self, points)`
  - `intersects(self, other)` 返回闭凸集相交关系，不重新构建凸包层级。
  - `get_support_indices(self, directions)` 返回每个查询方向的极值顶点原始编号。

<a id="sindre_cgal-convex_spherical_intersection"></a>

## sindre_cgal.convex_spherical_intersection

[源码与参数说明](../../src/sindre_cgal/convex_spherical_intersection.py)

- 类 `ConvexSphericalIntersection` 精确的原始整数射线以及供数值计算使用的近似单位向量。
- `intersect_convex_spherical_polygons(left, right)` 求单位球上两个严格凸闭多边形的全维交集。

<a id="sindre_cgal-curved_sweep"></a>

## sindre_cgal.curved_sweep

[源码与参数说明](../../src/sindre_cgal/curved_sweep.py)

- `curves_intersect(segments=(), arcs=(), *, include_shared_endpoints=False)` 检查原生扫掠中是否相交；可将输入曲线仅共用端点也视为相交。
- `get_curve_intersection_events(segments=(), arcs=(), *, include_endpoints=False)` 返回原生扫掠事件坐标 (K,2)，可包括所扫掠单调段的端点。
- `split_curves_at_intersections(segments=(), arcs=(), *, multiple_overlaps=False)` 返回 (kind, geometry)，重叠原语可按入射次数保留，不生成折线。

<a id="sindre_cgal-deformation"></a>

## sindre_cgal.deformation

[源码与参数说明](../../src/sindre_cgal/deformation.py)

- `deform_mesh(mesh, roi, controls, target_positions, *, method='spokes_and_rims', iterations=10, tolerance=0.0001, sre_arap_alpha=None)` 将控制点移到目标坐标，只允许 ROI 内顶点变动。

<a id="sindre_cgal-dynamic_hull_3"></a>

## sindre_cgal.dynamic_hull_3

[源码与参数说明](../../src/sindre_cgal/dynamic_hull_3.py)

- 类 `DelaunayHull3` 保留原生 Delaunay 三角剖分。站点编号稳定、删除后不复用。
  - `__init__(self, points)`
  - `insert(self, points)` 批量添加互异有限站点，返回稳定编号。预检失败不改变已有站点。
  - `remove(self, ids)` 按稳定编号删除站点，拒绝未知及重复编号。
  - `get_dimension(self)` 返回当前仿射维数；空输入为 -1。
  - `get_sites(self)` 当前活动站点编号与 XYZ 坐标快照，不改变原生状态。
  - `get_faces(self)` 返回闭凸包的朝外三角面，引用稳定编号；低维返回空三角面。

<a id="sindre_cgal-edge_threshold_components"></a>

## sindre_cgal.edge_threshold_components

[源码与参数说明](../../src/sindre_cgal/edge_threshold_components.py)

- `get_edge_threshold_components(vertices, edges, radii)` 按距离阈值过滤原有无向边并返回 (labels, sizes)。

<a id="sindre_cgal-envelope_2"></a>

## sindre_cgal.envelope_2

[源码与参数说明](../../src/sindre_cgal/envelope_2.py)

- 类 `EnvelopeDiagram1` 完整 x 分区，包括未覆盖及无界区间；端点事件单独记录。
- `get_curved_envelope(segments=(), arcs=(), *, side='lower', x_monotone=False)` 计算线段 (N,2,2) 与圆弧 (M,3,2) 的下/上包络。
- `get_linear_envelope(primitives=(), *, side='lower')` 计算线性原语的包络，包括射线/直线真正无限的获胜区间。

<a id="sindre_cgal-fixed_alpha_shape"></a>

## sindre_cgal.fixed_alpha_shape

[源码与参数说明](../../src/sindre_cgal/fixed_alpha_shape.py)

- 类 `FixedAlphaShape3D` 指定一次 alpha；增删站点时使用原生局部更新而不是计算完整临界谱。
  - `__init__(self, points, alpha, *, weights=None)`
  - `alpha(self)` 固定的平方半径或带权幂阈值。
  - `insert(self, point, *, weight=0)` 插入一站点，返回不重用的原始编号；重合站点返回已有编号。
  - `remove(self, vertex_id)` 删除可见站点；保护原生带权剖分的隐藏点，不允许带权降维删除。
  - `get_hidden_vertices(self)` 返回当前被其他带权站点隐藏的原始编号。
  - `get_shape(self, *, regularized=True)` 返回 (实体四面体, 朝外边界, 奇异面, 奇异边, 奇异顶点)。

<a id="sindre_cgal-furthest_delaunay_nd"></a>

## sindre_cgal.furthest_delaunay_nd

[源码与参数说明](../../src/sindre_cgal/furthest_delaunay_nd.py)

- `get_furthest_delaunay_triangulation(points)` 返回高维最远点 Delaunay 的 (cells, representatives)。

<a id="sindre_cgal-generalized_polygon_gluings"></a>

## sindre_cgal.generalized_polygon_gluings

[源码与参数说明](../../src/sindre_cgal/generalized_polygon_gluings.py)

- 类 `GeneralizedPolygonTopology` 保持原始侧边号的商曲面拓扑和定向分类。
- `analyze_generalized_polygon_gluings(side_counts, pairings=None, *, same_direction=False)` 以 CGAL 广义映射粘接多边形，返回可定向性与曲面分类。

<a id="sindre_cgal-geodesics"></a>

## sindre_cgal.geodesics

[源码与参数说明](../../src/sindre_cgal/geodesics.py)

- `heat_geodesic_distances(mesh: Mesh, sources: List[int]) -> NDArray`
- `heat_geodesic_distances(mesh: VerticesFaces, sources: List[int]) -> NDArray`
- `heat_geodesic_distances(mesh: MeshInput, sources: List[int]) -> NDArray` Compute geodesic distances from source vertices using the heat method.
- 类 `HeatGeodesicSolver` Precomputed heat method solver for repeated geodesic queries.
  - `__init__(self, mesh: Mesh) -> None`
  - `__init__(self, mesh: VerticesFaces) -> None`
  - `__init__(self, mesh: MeshInput) -> None`
  - `solve(self, sources: List[int]) -> NDArray` Compute geodesic distances from source vertices.
  - `num_vertices(self) -> int` Number of vertices in the mesh.
- `geodesic_isolines_split(mesh: Mesh, sources: List[int], isovalues: List[float]) -> List[VerticesFacesNumpy]`
- `geodesic_isolines_split(mesh: VerticesFaces, sources: List[int], isovalues: List[float]) -> List[VerticesFacesNumpy]`
- `geodesic_isolines_split(mesh: MeshInput, sources: List[int], isovalues: List[float]) -> List[VerticesFacesNumpy]` Split mesh into components along geodesic isolines.
- `geodesic_isolines(mesh: Mesh, sources: List[int], isovalues: List[float]) -> PolylinesNumpy`
- `geodesic_isolines(mesh: VerticesFaces, sources: List[int], isovalues: List[float]) -> PolylinesNumpy`
- `geodesic_isolines(mesh: MeshInput, sources: List[int], isovalues: List[float]) -> PolylinesNumpy` Extract isoline polylines from geodesic distance field.
- `exact_geodesic_distances(mesh: MeshInput, sources: List[int], *, return_sources: Literal[False]=False) -> NDArray`
- `exact_geodesic_distances(mesh: MeshInput, sources: List[int], *, return_sources: Literal[True]) -> Tuple[NDArray, NDArray]`
- `exact_geodesic_distances(mesh: MeshInput, sources: List[int], *, return_sources: bool=False) -> Union[NDArray, Tuple[NDArray, NDArray]]` Exact polyhedral geodesic distances from a set of source vertices.
- `exact_geodesic_distances_from_points(mesh: MeshInput, points: PointsLike, *, return_sources: Literal[False]=False) -> NDArray`
- `exact_geodesic_distances_from_points(mesh: MeshInput, points: PointsLike, *, return_sources: Literal[True]) -> Tuple[NDArray, NDArray]`
- `exact_geodesic_distances_from_points(mesh: MeshInput, points: PointsLike, *, return_sources: bool=False) -> Union[NDArray, Tuple[NDArray, NDArray]]` Exact geodesic distances from source points located on the surface.
- 类 `ExactGeodesicSolver` Exact geodesic solver retaining one mesh across source sets.
  - `__init__(self, mesh: Mesh) -> None`
  - `__init__(self, mesh: VerticesFaces) -> None`
  - `__init__(self, mesh: MeshInput) -> None`
  - `solve(self, sources: List[int], *, return_sources: Literal[False]=False) -> NDArray`
  - `solve(self, sources: List[int], *, return_sources: Literal[True]) -> Tuple[NDArray, NDArray]`
  - `solve(self, sources: List[int], *, return_sources: bool=False) -> Union[NDArray, Tuple[NDArray, NDArray]]` Exact geodesic distances from source vertices.
  - `solve_from_points(self, points: PointsLike, *, return_sources: Literal[False]=False) -> NDArray`
  - `solve_from_points(self, points: PointsLike, *, return_sources: Literal[True]) -> Tuple[NDArray, NDArray]`
  - `solve_from_points(self, points: PointsLike, *, return_sources: bool=False) -> Union[NDArray, Tuple[NDArray, NDArray]]` Exact geodesic distances from source points located on the surface.
  - `get_shortest_paths(self, sources: Sequence[int], targets: Sequence[int])` 查询目标顶点到最近源顶点的曲面路径。
  - `get_shortest_paths_from_points(self, sources: PointsLike, targets: PointsLike)` 将三维源与目标投影到曲面，返回目标到源的真实曲面路径。
  - `get_shortest_paths_from_face_locations(self, sources: Sequence[FaceLocation], targets: Sequence[FaceLocation]) -> tuple[list[NDArray], NDArray, NDArray]` 查询指定曲面位置到最近源位置的路径，不进行 XYZ 投影。
  - `get_distances_to_vertices(self, targets, *, sources=None)` 仅查询目标顶点子集，保留重复目标及输入顺序。
  - `get_distances_to_face_locations(self, targets)` 从现有源集查询连续曲面点的距离和最近源编号，不生成路径。
  - `get_distances_from_face_locations(self, sources, targets)` 使用显式曲面源，仅查询连续点距离与最近源列表位置。
  - `get_shortest_path_simplices_from_face_locations(self, sources, targets)` 原生有序单纯形路径，从目标到源；不可达时路径为空。
  - `get_shortest_path_simplices_to_vertices(self, targets)` 从当前源集查询目标顶点的原生单纯形序列和源编号。
  - `get_face_locations(self, points)` 返回每个三维点最近曲面位置的原始面行号和按原面排列的重心。
  - `get_ray_face_locations(self, origins, directions)` 返回射线最近点交的面行号与重心，不将共面交叠段视为点交。
  - `add_vertex_sources(self, sources)` 追加顶点源并返回稳定源 ID；首次编辑从空源集开始。
  - `add_face_sources(self, sources)` 追加带原始面身份的连续曲面源并返回稳定源 ID。
  - `remove_sources(self, source_ids)` 按稳定源 ID 删除；源变更后 CGAL 在下一次查询重建序列树。
  - `clear_sources(self)` 清空当前源集；已发出的编辑 ID 不会复用。
  - `get_source_ids(self)` 查询当前通过 add_* 编辑建立的稳定源 ID。
  - `num_vertices(self) -> int` Number of vertices in the mesh.

<a id="sindre_cgal-geodesics_exact_sqrt"></a>

## sindre_cgal.geodesics_exact_sqrt

[源码与参数说明](../../src/sindre_cgal/geodesics_exact_sqrt.py)

- `get_exact_sqrt_geodesic_distances(mesh, sources, targets=None, *, return_sources=False)` 用 CGAL 的 CORE 精确平方根内核求顶点曲面距离，不改变默认后端。

<a id="sindre_cgal-geometry_classification"></a>

## sindre_cgal.geometry_classification

[源码与参数说明](../../src/sindre_cgal/geometry_classification.py)

- `get_pointset_eigenfeatures(points, *, neighbors=12)` 返回每点三个升序的归一化局部协方差特征值，按输入行排列。
- 类 `SavedGeometryRandomForest` 已校验的可信模型快照。只有预测时才在一次性子进程原生载入。
  - `__init__(self, payload, *, trusted=False)`
  - `get_classes(self)` 返回原训练类编号，顺序与概率列对应。
  - `predict(self, features, *, timeout=120.0)` 在一次性子进程载入模型，再返回各行原类别标签。
  - `predict_proba(self, features, *, timeout=120.0)` 在一次性子进程载入模型，再返回各行原生分类得分。
- 类 `GeometryRandomForest` 以 CGAL ETHZ 随机森林学习点或网格等几何元素的数值特征。
  - `__init__(self, features, labels, *, trees=25, max_depth=20)`
  - `save_configuration(self)` 返回此模型的当前版本二进制快照，可用 Path.write_bytes 保存。
  - `load_configuration(payload, *, trusted=False)` 校验本库保存的可信快照。不在调用进程反序列化 CGAL 原生状态。
  - `get_classes(self)` 返回排序后的原始类别编号，也是预测概率的列顺序。
  - `predict(self, features)` 返回各行的原始类别编号；得分相同时优先较小编号。
  - `predict_proba(self, features)` 返回 (Q,C) 森林分类得分；每行和约为 1，不代表独立校准的置信度。

<a id="sindre_cgal-geometry_classification_modes"></a>

## sindre_cgal.geometry_classification_modes

[源码与参数说明](../../src/sindre_cgal/geometry_classification_modes.py)

- `get_pointset_multiscale_features(points, *, scales=3, voxel_size=None)` 返回 (N,F) 原生 CGAL 多尺度点特征与 F 个列名；保留点行序。
- `get_mesh_classification_features(mesh, *, scales=3, voxel_size=None)` 返回 (F,K) 原生 CGAL 面特征与 K 个列名；每行对应原始三角面。
- `get_cluster_classification_features(points, cluster_ids, *, point_features=None)` 返回 (排序后的簇 ID, (C,F) 特征, 列名)，忽略标签 -1。
- `classify_weighted_features(features, weights, effects, *, classes=None)` 按显式权重和效应分类，返回原始类别 ID 与未校准的原生得分。
- `train_weighted_feature_classifier(features, labels, *, trials=128)` 监督返回 (类别 ID, 权重, 效应, 训练集平均 IoU)。
- `classify_with_local_smoothing(points, scores, *, neighbors=12, classes=None)` 用原生 K 近邻平均分类得分，返回每点类别；包含本点。
- `classify_with_graphcut(points, scores, *, neighbors=12, strength=1.0, subdivisions=1, classes=None)` 用原生图割修整类别标签；要求得分严格正且 XY 有有限非零面积。
- `evaluate_classification(ground_truth, predicted, *, classes=None)` 返回类别、混淆矩阵、逐类指标和原生汇总指标。

<a id="sindre_cgal-geometry_primitives"></a>

## sindre_cgal.geometry_primitives

[源码与参数说明](../../src/sindre_cgal/geometry_primitives.py)

- `get_orientation(simplex)` 返回二维或三维单纯形的方向 -1、0、+1，支持任意前导批维。
- `get_circumball_side(simplex, query)` 外接圆或球的内部 +1、边界 0、外部 -1；与顶点绕序无关。
- `get_min_enclosing_ball(points)` 返回最小包围圆/球的 (center, radius)；允许重复点，不允许空输入。
- `get_min_bounding_rectangle(points)` 返回最小面积矩形的四个有序边界角点；要求非共线二维坐标。
- `fit_pointset_line(points)` 三维点拟合直线，返回 (centroid, unit_direction, fit_quality)。
- `fit_pointset_plane(points)` 三维点拟合平面，返回 (centroid, unit_normal, fit_quality)。
- `get_oriented_bounding_box(points)` 为非共面三维点返回接近最小体积的八个有序包围盒角点。
- `get_convex_hull_distance(left, right)` 计算两点集凸包的最短距离，返回 (平方距离, 左右见证点, 左右支撑行号)。
- `get_oriented_circumball_side(simplex, query)` 返回带绕向的二维外接圆或三维外接球侧，-1/0/1。
- `get_rational_rotation_2(direction, *, epsilon=1e-08, exact=False)` 由二维方向和误差上界构造原生有理旋转。
- `fit_geometry_line(items, *, kind='points', measure=None)` 按图元测度拟合，返回 (质心, 单位方向, 拟合质量)。
- `fit_geometry_plane(items, *, kind='points', measure=None)` 按图元测度拟合平面，返回 (质心, 单位法线, 拟合质量)。
- `get_geometry_centroid(items, *, kind='points', measure=None)` 返回同一组 3D 图元按点数、长度、面积或体积积分得到的原生质心。
- `get_geometry_barycenter(points, weights)` 对三维点计算原生带权重心。权重和不能为零。

<a id="sindre_cgal-geometry_weights"></a>

## sindre_cgal.geometry_weights

[源码与参数说明](../../src/sindre_cgal/geometry_weights.py)

- `get_local_weights(points, *, method='cotangent')` 批量计算原始局部权重，输入行序为 [p0, p1, p2, query]。
- `get_triangle_region_areas(triangles, *, method='barycentric')` 批量计算三角形贡献；重心与混合 Voronoi 面积归属于中间顶点。
- `get_distance_weights(sites, query, *, method='inverse_distance', power=2.0)` 逐行计算逆距离或 Shepard 权重；query 可广播单个查询位置。
- `get_three_point_weights(items, *, power=1.0)` 计算二维三点参数族权重。items 每项为 [左点, 中点, 右点, 查询点]。

<a id="sindre_cgal-halfedge_face_join"></a>

## sindre_cgal.halfedge_face_join

[源码与参数说明](../../src/sindre_cgal/halfedge_face_join.py)

- 类 `CoplanarFaceJoinResult` 合并后的面数组、输出面对应的原始行号及合并来源。
- `join_coplanar_faces(vertices, face_offsets, face_vertices, edge)` 删除选定内边，将两侧的简单共面多边形并为一面，不三角化。

<a id="sindre_cgal-halfspace_projection"></a>

## sindre_cgal.halfspace_projection

[源码与参数说明](../../src/sindre_cgal/halfspace_projection.py)

- `project_points_to_halfspaces(points, normals, offsets)` 把每个查询点正交投影到二维或三维闭凸区域。
- `get_halfspace_interior_point(normals, offsets)` 调用原生线性规划获取严格满足所有三维半空间的内部点。
- `get_halfspace_intersection(normals, offsets, *, interior=None, method='dual')` 计算有界且有体积的三维闭凸交集，返回顶点和朝外三角面。

<a id="sindre_cgal-hexahedral_complex"></a>

## sindre_cgal.hexahedral_complex

[源码与参数说明](../../src/sindre_cgal/hexahedral_complex.py)

- `get_hexahedral_incidence(vertices, cells)` 拼合已有六面体，返回 (facets, cell_facets, signs, facet_cells, boundary)。

<a id="sindre_cgal-high_dimensional_geometry"></a>

## sindre_cgal.high_dimensional_geometry

[源码与参数说明](../../src/sindre_cgal/high_dimensional_geometry.py)

- `get_delaunay_triangulation(points)` 返回 4 至 8 维点集的 (cells, neighbors, hull, representatives)。

<a id="sindre_cgal-hyperbolic_disk"></a>

## sindre_cgal.hyperbolic_disk

[源码与参数说明](../../src/sindre_cgal/hyperbolic_disk.py)

- 类 `HyperbolicDelaunay2` 圆盘原生 Delaunay 状态。向边界外的理想点仅在特定原生对偶中作为输出。
  - `__init__(self, points=(), *, traits='circular')`
  - `insert(self, points)` 返回输入行对应的稳定站点号；与已有坐标相同的站点沿用旧号。
  - `remove(self, ids)` 移除当前的稳定站点 ID，批量验证，不复用已经删除的 ID。
  - `get_topology(self)` 原生面与边按当前快照编号；其顶点条目仍为稳定站点 ID。
  - `locate(self, point)` 用原生双曲谓词分类定位，返回当前面行号和稳定站点号。
  - `get_dual_vertex(self, face)` 查询原生双曲 Voronoi 面中心。
  - `get_dual_edge(self, edge)` 查询原生双曲对偶边，保留解析圆弧、直径或共点判定。
  - `is_valid(self)` 运行 CGAL 原生状态有效性谓词。
- `get_geodesic(start, end, *, traits='circular')` 圆盘两点的原生双曲测地线，不用直线折段逼近。
- `get_geodesic_triangle(points, *, traits='circular')` 三非共线圆盘点的三个解析原生双曲测地边。

<a id="sindre_cgal-hyperbolic_surface"></a>

## sindre_cgal.hyperbolic_surface

[源码与参数说明](../../src/sindre_cgal/hyperbolic_surface.py)

- 类 `Genus2HyperbolicTriangulation` 六个局部图幅和九条成对粘合边，商空间中恰有一个顶点。
- `generate_genus2_hyperbolic_domain(seed)` 从 CGAL 的固定 seed 工厂取得四个逆时针顶点，负坐标补余四个。
- `triangulate_genus2_hyperbolic_domain(vertices, *, centered=False)` 精确剖分基本域 (p0,p1,p2,p3,-p0,-p1,-p2,-p3)，仅支持对边粘合。
- `is_valid_genus2_hyperbolic_domain(vertices)` 使用 CGAL 本地组合/图幅校验；违反精确基本域约束的输入报错。
- 类 `HyperbolicIsometry2` 构造 Poincaré 圆盘原生等距变换，点映射和复合均保持精确有理数。
  - `__init__(self, native=None)`
  - `translation(cls, point, *, inverse=False)` 输入点移到原点，inverse=True 返回反向原生平移。
  - `rotation(cls, direction)` 从圆盘内非零复数方向 a 构造绕原点乘 a/conjugate(a) 的旋转。
  - `apply(self, point)` 返回由两个 Fraction 组成的精确圆盘点。
  - `compose(self, other)` 原生复合；先施加 other，再施加当前变换。

<a id="sindre_cgal-hyperbolic_triangulation"></a>

## sindre_cgal.hyperbolic_triangulation

[源码与参数说明](../../src/sindre_cgal/hyperbolic_triangulation.py)

- `get_hyperbolic_delaunay(points)` 返回 (faces, edges, representatives)，均为 int32 原始点索引。

<a id="sindre_cgal-interpolation"></a>

## sindre_cgal.interpolation

[源码与参数说明](../../src/sindre_cgal/interpolation.py)

- 类 `NaturalNeighborInterpolator2D` 从 (N,2) 非共线、互不重复的有限点建立可复用的插值器。
  - `__init__(self, sites)`
  - `get_weights(self, queries)` 返回 (offsets, indices, weights)，按查询存储压缩行权重。
  - `get_leave_site_weights(self, indices)` 查原站点排除自身后的原生自然邻居坐标，凸包站点返回空行。
  - `fit_gradients(self, values)` 用排除自身的自然邻居拟合内部站点梯度，凸包站点为 NaN。
  - `interpolate(self, queries, values, *, method='linear', gradients=None)` 自然邻域插值，凸包外结果为 NaN，不做外推。
- 类 `RegularNeighborInterpolator2D` 复用原生二维加权正则剖分的邻域坐标和 Sibson 梯度。
  - `__init__(self, sites, site_weights)`
  - `get_weights(self, queries, *, query_weights=None)` 返回按查询行组织的正则邻居 CSR；查询权重默认零。
  - `get_leave_site_weights(self, indices)` 按原站点索引排除自身；隐藏或凸包站点不返回邻居。
  - `fit_gradients(self, values)` 按可见内部站点的原生正则邻居拟合，隐藏或外部站点为 NaN。
  - `interpolate(self, queries, values, *, query_weights=None)` 正则邻域加权插值，查询没有有效功率邻域时返回 NaN。
- `fit_sibson_gradient_2d(query, query_value, neighbors, weights, values)` 用指定查询值和邻域权重拟合原生 Sibson 梯度，要求邻域满秩。
- `get_polygon_barycentric_coordinates(polygon, queries, *, method='mean_value', policy='precise', extrapolate=False)` 返回 (Q,N) 广义重心权重，一列对应一个原多边形顶点。
- `get_polygon_barycentric_weights(polygon, queries, *, method='mean_value')` 返回原生未归一化的快速权重，严格限于多边形内部。
- `get_segment_barycentric_coordinates(segment, queries)` 返回一条非退化 (2,2) 线段的重心坐标，支持同一直线的有符号外推。
- `get_triangle_barycentric_coordinates(triangle, queries)` 返回非退化 (3,2) 三角形的批量重心坐标，允许域外有符号结果。
- `get_polygon_boundary_coordinates(polygon, queries)` 返回 (边界命中布尔表, 权重)，非边界位置权重整行 NaN。
- 类 `HarmonicCoordinates2` 在可复用原生受限 Delaunay 域中计算有限元调和坐标。
  - `__init__(self, polygon, *, max_edge_length)`
  - `get_delaunay_domain(self)` 返回 (节点坐标, 三角形索引, 边界节点布尔表)，索引为原生域编号。
  - `get_weights(self, queries)` 按查询位置返回 (Q,N) 权重；区域外整行 NaN。
  - `get_node_weights(self, indices)` 按当前离散域的节点编号读取权重，列按原始多边形顶点排序。
  - `get_all_node_weights(self)` 按当前网格节点顺序一次返回全部原生 FEM 权重。
- `get_surface_neighbor_coordinates(samples, queries, normals, *, return_certificate=False, radius=None)` 返回曲面切平面 Voronoi 邻域的 CSR 偏移、源行及归一化坐标。
- `get_surface_neighbor_indices(samples, queries, normals, *, return_certificate=False, radius=None)` 只返回曲面切平面正则剖分一环邻居的 CSR 偏移和原样本行。

<a id="sindre_cgal-intersections"></a>

## sindre_cgal.intersections

[源码与参数说明](../../src/sindre_cgal/intersections.py)

- `intersection_mesh_mesh(A: VerticesFaces, B: VerticesFaces) -> PolylinesNumpy` Compute the intersection of tow meshes.

<a id="sindre_cgal-interval_index"></a>

## sindre_cgal.interval_index

[源码与参数说明](../../src/sindre_cgal/interval_index.py)

- 类 `IntervalIndex` 构造 CGAL 区间跳表，使用 float64 端点与原始区间行号。
  - `__init__(self, intervals, *, closed=(True, True))`
  - `insert(self, intervals, *, closed=(True, True))` 插入区间批次，返回每一行的新 int32 编号；编号递增且不复用。
  - `remove(self, ids)` 删除一维整数编号数组中的区间；不存在、已删除或重复编号均拒绝。
  - `get_containing(self, points)` 返回 (offsets, interval_ids)，均为 int32 一维数组。

<a id="sindre_cgal-intrinsic_geodesics"></a>

## sindre_cgal.intrinsic_geodesics

[源码与参数说明](../../src/sindre_cgal/intrinsic_geodesics.py)

- `get_intrinsic_heat_geodesic_distances(mesh, sources)` 以 CGAL 内蕴 Delaunay 热法逐源求距离，再取逐顶点最小值。
- 类 `NativeHeatGeodesicSolver` 复用 CGAL 原生热法预处理和分解；原默认 HeatGeodesicSolver 不变。
  - `__init__(self, mesh, *, method='intrinsic_delaunay', mollify_degenerate_faces=False)`
  - `set_sources(self, sources)` 设置整组源点，空序列清除。
  - `add_sources(self, sources)` 添加源顶点；重复项不改变源集。
  - `remove_sources(self, sources)` 删除指定源顶点；不存在的源保持不变。
  - `get_sources(self)` 返回排序后的源顶点行号。
  - `get_distances(self, *, joint=False)` 返回逐顶点原生估计；联合多源必须明确设 joint=True。
- `get_direct_heat_geodesic_distances(mesh, sources, *, joint=False)` 在原三角剖分上使用 CGAL Direct 热法；联合多源需 joint=True。

<a id="sindre_cgal-isolation"></a>

## sindre_cgal.isolation

[源码与参数说明](../../src/sindre_cgal/isolation.py)

- 类 `WorkerCrashedError` 工作进程提前退出；该任务未重试。
  - `__init__(self, algorithm, pid, exitcode)`
- 类 `AlgorithmTimeoutError` 本次任务超时；出问题的工作进程已被结束。
- 类 `RemoteAlgorithmError` 工作进程报告的 Python 错误；原错误类型与调用栈保留为文本。
  - `__init__(self, algorithm, remote_type, remote_traceback)`
- 类 `IsolatedAlgorithmPool` 复用独立工作进程；每个进程一次只处理一项，崩溃或超时不影响其他通道。
  - `__init__(self, max_workers=2, *, timeout=120.0)`
  - `submit(self, algorithm, /, *args, **kwargs)` 提交 module:function；参数和返回值可直接使用普通 NumPy 数组。
  - `run(self, algorithm, /, *args, **kwargs)` 同步执行；适合单项调用，批量并行使用 submit。
  - `run_once(algorithm, /, *args, timeout=120.0, **kwargs)` 在新解释器里只执行一个可信任务，返回后总是回收该进程。
  - `shutdown(self, wait=True, *, cancel_futures=False)` 关闭池；wait=False 时仍会在已领取任务结束后回收进程。

<a id="sindre_cgal-isolines"></a>

## sindre_cgal.isolines

[源码与参数说明](../../src/sindre_cgal/isolines.py)

- `isolines(mesh: Mesh, scalars: Union[str, Sequence[float]], isovalues: Optional[List[float]]=None, n: Optional[int]=None, resample: Union[int, bool]=True, smoothing: int=0) -> PolylinesNumpy` Extract isoline polylines from vertex scalar field.

<a id="sindre_cgal-isosurfacing"></a>

## sindre_cgal.isosurfacing

[源码与参数说明](../../src/sindre_cgal/isosurfacing.py)

- `get_grid_isosurface(values, level=0.0, *, origin=(0, 0, 0), spacing=(1, 1, 1), method='topological_marching_cubes', quads=False, triangulation='diagonal', constrain_to_cell=True)` 返回 (vertices, faces)：标量 values[i,j,k] 位于 origin+spacing*(i,j,k)。
- `get_implicit_isosurface(scalar, bounds, resolution, level=0.0, *, method='topological_marching_cubes', gradient=None, difference_step=None, edge_intersection='auto', bisection_steps=32, bisection_tolerance=1e-09, quads=False, triangulation='diagonal', constrain_to_cell=True, callback_limit=2000000)` 从连续函数 scalar(x,y,z) 提取等值面，不要求调用方预采样。

<a id="sindre_cgal-kernel_d_predicates"></a>

## sindre_cgal.kernel_d_predicates

[源码与参数说明](../../src/sindre_cgal/kernel_d_predicates.py)

- `get_affine_rank(points)` 返回 (...,N,D) 点批各自的仿射维数；空点集为 -1，单点为 0。
- `get_simplex_orientation(simplices)` 返回 (...,D+1,D) 单纯形方向：-1、0、+1，0 表示仿射退化。
- `is_in_simplex(simplices, queries)` 检测每个查询是否落在对应闭单纯形内，含边界。
- `get_circumsphere_side(simplices, queries)` 对满维非退化单纯形的外接球分类：外部 -1、球面 0、内部 +1。
- `compare_squared_distances(centers, left, right)` 比较对应中心到左点、右点的平方距离，返回 -1、0、+1。
- `compare_lexicographic_points(left, right)` 逐行以原生精确字典序比较，返回 -1/0/1。
- `get_squared_distances(left, right)` 逐行计算各维均参与的平方距离，转换为 float64。
- `get_oriented_circumsphere_side(simplex, queries)` 返回定向外接球侧；交换两个定义点会翻转符号。
- `get_sphere_center(simplex)` 计算 d+1 个仿射无关点定义的外接球中心。
- `get_hyperplane_side(coefficients, queries)` 对 d+1 个系数定义的超平面返回 -1/0/1。
- `affine_transform_points(points, matrix)` 用原生仿射变换对象作用于点，拒绝透视矩阵。
- `do_intersect_linear_objects(left, right)` 原生判断线、射线、线段或其与超平面的相交。两个超平面不支持。
- `get_linear_object_intersection(left, right)` 返回 None 或 (point/line/ray/segment, points)，无界对象不会被截断。

<a id="sindre_cgal-labeled_volume_meshing"></a>

## sindre_cgal.labeled_volume_meshing

[源码与参数说明](../../src/sindre_cgal/labeled_volume_meshing.py)

- `generate_labeled_volume_mesh(fields, *, cell_size, material_ids=None, origin=(0.0, 0.0, 0.0), spacing=(1.0, 1.0, 1.0), facet_size=None, facet_distance=None, facet_angle=25.0, cell_radius_edge_ratio=3.0, max_vertices=100000, seed=0)` 从规则网格的有界材料场生成原生 CGAL Mesh_3 四面体。

<a id="sindre_cgal-lattice_volumes"></a>

## sindre_cgal.lattice_volumes

[源码与参数说明](../../src/sindre_cgal/lattice_volumes.py)

- `get_lattice_simplex_volumes(simplices)` 输入 (...,3,2) 三角形或 (...,4,3) 四面体，返回 Python 整数数组。

<a id="sindre_cgal-material_interfaces"></a>

## sindre_cgal.material_interfaces

[源码与参数说明](../../src/sindre_cgal/material_interfaces.py)

- `get_material_interfaces(vertices, cells, materials, material=None)` 提取已有体网格的界面，不重网格化：返回 (faces, face_cells, face_materials, junction_edges)。

<a id="sindre_cgal-matrix_search"></a>

## sindre_cgal.matrix_search

[源码与参数说明](../../src/sindre_cgal/matrix_search.py)

- `get_monotone_matrix_extrema(matrix, *, objective='maximum')` 逐行返回全单调矩阵最大/最小值的列号，并列取最左。
- `get_sorted_matrix_match(matrices, bound=None, *, predicate=None)` 在有序矩阵族中返回最小可行值及 (矩阵号, 行号, 列号)。

<a id="sindre_cgal-measure"></a>

## sindre_cgal.measure

[源码与参数说明](../../src/sindre_cgal/measure.py)

- `mesh_area(mesh: VerticesFaces) -> float` Compute the area of a triangle mesh.
- `mesh_volume(mesh: VerticesFaces) -> float` Compute the volume of a closed triangle mesh.
- `mesh_centroid(mesh: VerticesFaces) -> list[float]` Compute the centroid of a the volume of a closed triangle mesh.
- `get_face_areas(mesh: VerticesFaces, *, squared=False) -> np.ndarray` 按原面顺序返回面积；squared=True 直接计算原生面积平方。
- `get_mesh_normals(mesh: VerticesFaces, *, polygons=False) -> tuple[np.ndarray, np.ndarray]` 按原面/点顺序返回法线；polygons=True 接受有向的简单平面多边形。
- `get_sharp_edges(mesh: VerticesFaces, angle: float, *, include_boundary: bool=False) -> np.ndarray` 按二面折角（度）提取锐边，返回原顶点索引对。
- `get_face_component_ids(mesh: VerticesFaces, *, constrained_edges=None, sharp_angle=None) -> np.ndarray` 逐面返回连通分量。可把指定已有边或超过二面角阈值的锐边视为阻断。
- `get_edge_lengths(mesh: VerticesFaces, edges, *, squared=False)` 按输入顶点对顺序返回原生边长或边长平方，边必须已存在。
- `get_boundary_length(mesh: VerticesFaces, edge)` 从一个无向边界边的两端顶点行号查所在环的周长。
- `get_longest_boundary(mesh: VerticesFaces)` 返回 (周长, 代表有向边界半边的两端行号)；无边界返回 (0, None)。
- `get_face_aspect_ratios(mesh: VerticesFaces)` 按原面顺序返回 CGAL 的最长边与最短高之比。
- `get_matching_faces(mesh, other_mesh)` 按顶点位置和相同绕序匹配面，返回 (配对, 左侧独有, 右侧独有) 原面行。
- `get_vertex_angle_sums(mesh: VerticesFaces)` 以度为单位返回原顶点的相邻面顶角和；孤立点为 0。
- `get_discrete_vertex_curvatures(mesh: VerticesFaces, *, method='gaussian')` 按原顶点返回 CGAL 原生离散高斯曲率或平均曲率大小，边界/孤立点为 NaN。
- `filter_mesh_components(mesh, *, components=None, seed_faces=None, keep_largest=None, min_size=None, invert=False, constrained_edges=None, sharp_angle=None, face_weights=None, dry_run=False)` 筛选连通分量，返回 ((顶点, 面), 原顶点行号, 原面行号)。
- `get_feature_incident_patches(mesh, face_patch_ids, feature_edges)` 用特征边判定特征顶点，返回每个原顶点的相邻片号（CSR offsets、值）。
- `split_mesh_face_patches(mesh, face_patch_ids)` 按外部逐面标签拆分 mesh，保留 0 到最大标签间的空片位置。

<a id="sindre_cgal-mesh_angle_smoothing"></a>

## sindre_cgal.mesh_angle_smoothing

[源码与参数说明](../../src/sindre_cgal/mesh_angle_smoothing.py)

- `smooth_mesh_angles(mesh, *, iterations=10, fixed_vertices=(), constrained_edges=(), project=True)` 执行原生 CGAL 角度平滑，返回 (vertices, faces)，不改变输入。

<a id="sindre_cgal-mesh_clipping"></a>

## sindre_cgal.mesh_clipping

[源码与参数说明](../../src/sindre_cgal/mesh_clipping.py)

- `clip_mesh_plane(mesh, plane, *, keep='negative', cap=False, keep_coplanar=True, allow_self_intersections=False, convex=False, polygonal=False)` 裁剪三角网格到 ax+by+cz+d 的指定一侧，返回 (vertices, faces)。
- `refine_mesh_plane(mesh, plane)` 沿平面细化三角网格，返回 (vertices, faces)，保留平面两侧。
- `clip_mesh_cutter(mesh, cutter, *, cap=False, keep_coplanar=True, read_only_cutter=False, allow_self_intersections=False)` 保留定向裁剪体内部的三角网格；反向裁剪体保留补侧。
- `clip_mesh_box(mesh, bounds, *, cap=False, keep_coplanar=True)` 保留盒内的三角表面。bounds 是 (min_xyz, max_xyz)，坐标严格有序。
- `split_mesh_cutter(mesh, cutter, *, read_only_cutter=False)` 沿三角裁剪器切开，复制接缝、保留两侧，不封口。两份输入均不改写。
- `split_mesh_box(mesh, bounds)` 沿盒边界切开三角网格，复制接缝，不丢弃盒内或外部。
- `split_mesh_plane(mesh, plane, *, polygonal=False)` 沿平面切开，不封口。支持返回原生多边形 (points, offsets, corners)。
- `refine_mesh_isovalue(mesh, values, level)` 按每个输入顶点的标量值细化三角网格。

<a id="sindre_cgal-mesh_hole_filling"></a>

## sindre_cgal.mesh_hole_filling

[源码与参数说明](../../src/sindre_cgal/mesh_hole_filling.py)

- 类 `HoleFillResult` 补孔后的网格及追加的面、顶点行号。
- 类 `FairedHoleFillResult` 选定孔的补片和独立平滑状态：True、False 或无新增顶点时 None。
- `get_mesh_boundary_loops(mesh)` 返回有向流形三角网格的边界环，每个环为原始 int32 顶点行号。
- `fill_mesh_hole(mesh, boundary, *, refine=False, density=math.sqrt(2.0), prefer_planar=True, allow_cubic=False, threshold_distance=None, use_delaunay=True)` 以 CGAL 原生方法补一个完整边界环，返回新网格和补片行号。
- `fill_and_fair_mesh_hole(mesh, boundary, *, density=math.sqrt(2.0), prefer_planar=True, allow_cubic=False, threshold_distance=None, use_delaunay=True, fairing_continuity=1)` 补指定孔并细化，仅平滑细化新增的内部顶点，原始网格和缝边不变。
- `triangulate_hole_polyline(points, *, prefer_planar=True, allow_cubic=False, third_points=None)` 从一条有序三维闭合边界生成三角补片，返回原点行号（int32）。

<a id="sindre_cgal-mesh_seams"></a>

## sindre_cgal.mesh_seams

[源码与参数说明](../../src/sindre_cgal/mesh_seams.py)

- `cut_mesh_seams(mesh, seam_edges)` 返回 (vertices, faces, source_vertex, seam_sides)。

<a id="sindre_cgal-meshing"></a>

## sindre_cgal.meshing

[源码与参数说明](../../src/sindre_cgal/meshing.py)

- `trimesh_remesh(mesh: VerticesFaces, target_edge_length: float | None=None, number_of_iterations: int=10, do_project: bool=True, protect_boundary: bool=False, protect_sharp_edges_angle_deg: float=0.0, keep_points=None, *, adaptive: bool=False, min_edge_length: float | None=None, max_edge_length: float | None=None, tolerance: float | None=None) -> VerticesFacesNumpy` 原生 CGAL 各向同性重网格化，支持均匀及曲率自适应尺寸场。
- `trimesh_dual(mesh: VerticesFaces, length_factor: float=1.0, number_of_iterations: int=10, angle_radians: float=0.9, scale_factor: float=1.0, fixed_vertices: list[int]=[]) -> tuple[np.ndarray, list[list[int]]]` Create a dual mesh from a triangular mesh with variable-length faces.

<a id="sindre_cgal-orthogonal_search"></a>

## sindre_cgal.orthogonal_search

[源码与参数说明](../../src/sindre_cgal/orthogonal_search.py)

- 类 `OrthogonalSearchIndex` 静态索引 1..3 维点、半开区间盒或混合轴，每次查询均返回原行号。
  - `__init__(self, lower, upper=None, *, axes=None)`
  - `get_window_matches(self, lower, upper)` 各点轴在窗口内，且各区间轴与窗口严格相交。空窗口返回空数组。
  - `get_window_enclosing(self, lower, upper)` 各点轴在窗口内，且各区间轴包含整个窗口。空窗口返回空数组。

<a id="sindre_cgal-parameterization"></a>

## sindre_cgal.parameterization

[源码与参数说明](../../src/sindre_cgal/parameterization.py)

- `parameterize_disk(mesh, *, method='mean_value', arap_lambda=None, boundary=None, corners=None, anchors=None, arap_iterations=None, arap_tolerance=None, authalic_iterations=None, return_diagnostics=False, timeout=None)` 返回原顶点顺序的 (N,2) UV，只接受已切开的一个拓扑圆盘。
- `parameterize_holed_surface(mesh, outer_boundary_edge, *, boundary='circle_arc_length', corners=None)` 在不补洞或切割的前提下，为 genus-0 连通曲面计算 Tutte UV。
- `parameterize_virtual_seams(mesh, seam_edges)` 用原生虚拟接缝和 MVC 得到 (M,3,2) 逐面角 UV，不复制原三维模型。
- `get_orbifold_cone_mapping(mesh, cones, seam_path)` 返回原始面角的切缝扇区行号及原生锥点角色，不求解 UV。
- `get_orbifold_shortest_seam(mesh, cones, *, timeout=120.0)` 依次用 CGAL 的网格边长最短路径连接锥点，返回原顶点行号。
- `parameterize_orbifold(mesh, cones, seam_path, *, shape='square', weights='cotangent', timeout=None)` 沿切缝做原生 Orbifold Tutte 参数化。
- `is_uv_injective(mesh, uv)` 检查外部 (N,2) UV 在原三角圆盘上是否全局一一对应。
- `postprocess_uv_mvc(mesh, uv)` 只对已有 (N,2) UV 执行原生 MVC 后处理，不重跑三维参数化。

<a id="sindre_cgal-periodic_alpha_shape"></a>

## sindre_cgal.periodic_alpha_shape

[源码与参数说明](../../src/sindre_cgal/periodic_alpha_shape.py)

- 类 `PeriodicAlphaResult2D` 二维形状的面、边界、奇异边 (ID, 周期偏移) 与孤立点 ID。
- 类 `PeriodicAlphaResult3D` 三维形状的胞元、边界、奇异面和边 (ID, 周期偏移) 与孤立点 ID。
- 类 `PeriodicAlphaShape2D` 在半开正方形周期域构建无权 Alpha 形状，保持原数据行号。
  - `__init__(self, points, *, period=1.0, origin=None)`
  - `get_shape(self, alpha, *, regularized=True)` 返回唯一周期单纯形；展开坐标为输入坐标加整数偏移乘周期。
  - `get_critical_alphas(self)` 返回原生临界谱的 float64 预览，单位是输入坐标单位的平方。
- 类 `PeriodicAlphaShape3D` 在半开立方体格中选择无权或正则周期剖分，保留真正跨缝拓扑。
  - `__init__(self, points, *, period=1.0, origin=None, weights=None)`
  - `get_shape(self, alpha, *, regularized=True)` 返回唯一周期胞元及低维 Alpha 边界，周期偏移与各角一一对应。
  - `get_hidden_vertices(self)` 返回未进入原生正则周期剖分的原始站点号。
  - `get_critical_alphas(self)` 返回原生临界谱的 float64 预览，坐标整体放大时按平方比例变化。

<a id="sindre_cgal-periodic_regular"></a>

## sindre_cgal.periodic_regular

[源码与参数说明](../../src/sindre_cgal/periodic_regular.py)

- `get_periodic_regular_triangulation(points, weights, *, period=1.0, origin=None)` 返回 (tetrahedra, offsets, representative_rows, hidden) 的 NumPy 数组。

<a id="sindre_cgal-periodic_triangulation"></a>

## sindre_cgal.periodic_triangulation

[源码与参数说明](../../src/sindre_cgal/periodic_triangulation.py)

- 类 `PeriodicDelaunay2` 在半开正方形域维护二维 Delaunay；稳定编号从输入行号开始。
  - `__init__(self, points, *, period=1.0, origin=None)`
  - `insert(self, point)` 插入一个周期点并返回新编号。
  - `remove(self, point_id)` 删除一个编号；拒绝未知或已经删除的编号。
  - `move(self, point_id, point)` 移动一个点并保留编号，目标不得被其他点占用。
  - `get_cover(self)` 返回 (当前覆盖张数, 可否用一张表示)。
  - `set_cover(self, sheets)` 转换为一张或九张覆盖；空对象和不安全的一张转换均拒绝。
  - `get_simplices(self, dimension=2, *, mode='unique')` 返回 (编号, 每个角的整数偏移)；维度 0/1/2 为点/边/面。
  - `locate(self, point)` 返回 (类别, 局部编号, 所在面的编号与偏移)；边编号为对面的角号。
  - `get_nearest_vertex(self, point)` 精确比较最短周期距离，等距选最小编号，空集合返回 None。
  - `get_circumcircle_side(self, face, point, *, offset=(0, 0), mode='unique')` 在所选面的副本对查询点的指定副本做精确有向圆谓词（-1/0/+1）。
  - `get_face_side(self, face, point, *, offset=(0, 0), mode='unique')` 查询点的指定副本位于所选面外/边界/内时分别返回 -1/0/+1。
  - `get_conflicts(self, point)` 返回原生冲突面和边界边；已存在的点返回两个空表。
  - `get_dual_points(self, *, stored=False)` 按面枚举返回原生 Voronoi 点，使用实际坐标，不强制回绕。
  - `get_dual_segments(self, *, stored=False)` 按边枚举返回原生 Voronoi 线段 (N,2,2)，保留两圆心的原生周期匹配。
- 类 `PeriodicDelaunay3` 在半开立方周期域维护三维原生 Delaunay，不自动回绕或合并重合点。
  - `__init__(self, points, *, period=1.0, origin=None)`
  - `insert(self, point)` 插入一个点并返回未使用过的编号。
  - `get_nearest_vertex(self, point)` 返回周期最近普通顶点编号，空剖分返回 None。
  - `get_sphere_side(self, cell, point, *, offset=(0, 0, 0), mode='unique')` 精确查询指定副本在所选单元外接球外/上/内，分别返回 -1/0/+1。
  - `get_periodic_sphere_side(self, cell, point, *, stored=False)` 调用原生周期外接球查询，以原生规则检查多个查询副本。
- 类 `PeriodicRegular3` 在半开立方域维护加权正则周期剖分，权重为平方距离单位。
  - `__init__(self, points, weights, *, period=1.0, origin=None)`
  - `insert(self, point, weight)` 插入加权站点并返回稳定编号，站点可能真实隐藏。
  - `get_hidden_ids(self)` 返回当前被原生正则剖分隐藏的站点编号，可随编辑重新显现。
  - `get_nearest_power_vertex(self, point)` 返回指定周期点的功率最近可见顶点，空剖分返回 None。
  - `get_power_sphere_side(self, cell, point, *, weight=0.0, offset=(0, 0, 0), mode='unique')` 精确查询指定加权副本在所选单元的功率球外/上/内（-1/0/+1）。
  - `get_periodic_power_sphere_side(self, cell, point, *, weight=0.0, stored=False)` 调用 CGAL 原生周期功率球查询，以原生规则检查多个查询副本。

<a id="sindre_cgal-periodic_volume_meshing"></a>

## sindre_cgal.periodic_volume_meshing

[源码与参数说明](../../src/sindre_cgal/periodic_volume_meshing.py)

- 类 `PeriodicVolumeMesher` 在长方体基本周期内用原生 CGAL 创建体网格。
  - `__init__(self, values=None, *, box=None, label_function=None, material_labels=None, level=0.0, mesh_both=True, seed=0)`
  - `generate(self, *, cell_size, facet_size=None, facet_distance=None, facet_angle=25.0, cell_radius_edge_ratio=3.0, max_vertices=100000)` 创建体网格快照；尺寸支持标量或周期三线性采样数组。
  - `refine(self, *, cell_size, facet_size=None, facet_distance=None, facet_angle=25.0, cell_radius_edge_ratio=3.0, max_vertices=100000)` 细化上一次成功保存的一覆盖复形，而不是重新生成。
  - `get_mesh(self)` 读取最近成功生成或细化的网格；返回独立数组。
  - `optimize(self, method, *, iterations=3, time_limit=5.0, sliver_bound=None, max_vertices=None)` 在独立复形副本上运行一项 CGAL 优化，返回 (mesh, status)。
- `generate_periodic_volume_mesh(values=None, *, level=0.0, cell_size, facet_size=None, facet_distance=None, facet_angle=25.0, cell_radius_edge_ratio=3.0, mesh_both=True, max_vertices=100000, seed=0, box=None, label_function=None, material_labels=None)` 生成周期四面体网格；缺省为单位立方体的原标量场入口。

<a id="sindre_cgal-planar_edge_flip"></a>

## sindre_cgal.planar_edge_flip

[源码与参数说明](../../src/sindre_cgal/planar_edge_flip.py)

- 类 `PlanarEdgeFlipResult` 翻转后的面、对边邻面、变更行号和新对角线。
- `flip_planar_triangulation_edge(vertices, faces, edge)` 只翻转既有二维三角剖分的一条内边，不重新三角化或移动顶点。

<a id="sindre_cgal-planar_mold_casting"></a>

## sindre_cgal.planar_mold_casting

[源码与参数说明](../../src/sindre_cgal/planar_mold_casting.py)

- `get_mold_pullout_edges(polygon, directions)` 返回每个平移方向的脱模出口边原始编号，不能脱模时为 -1。
- `get_mold_pullout_ranges(polygon)` 返回 (top_edges, boundary_directions, boundary_refs)。

<a id="sindre_cgal-planar_nef"></a>

## sindre_cgal.planar_nef

[源码与参数说明](../../src/sindre_cgal/planar_nef.py)

- 类 `PlanarNefSet` 可组合的精确平面集合，提供数组构造、集合运算及查询。
  - `__init__(self, native)`
  - `from_polygon(cls, vertices, *, closed=True)` 从简单无洞多边形构造，允许任意绕序与首尾重复。
  - `empty(cls)` 构造空集。
  - `plane(cls)` 构造整个二维平面。
  - `from_point(cls, point)` 用一个坐标构造仅包含该点的闭集合。
  - `from_segment(cls, endpoints)` 用两个不同端点构造闭线段。
  - `from_polygons(cls, polygons)` 通过 CGAL POLYGONS/JOIN 构造多个闭简单环，不做奇偶填充。
  - `from_polylines(cls, polylines)` 通过 CGAL POLYLINES 构造折线覆盖，允许相交或单点折线。
  - `from_halfplane(cls, coefficients, *, closed=True)` a*x+b*y+c >= 0 或 > 0 一侧的无界集合。
  - `is_empty(self)` 判断集合是否为空，孤立点或线段仍算非空。
  - `is_plane(self)` 判断集合是否包含整个平面，排除任一点即返回 False。
  - `contains(self, points)` 按集合而非其闭包判断，返回逐行布尔值。
  - `get_location(self, point)` 返回 (拓扑类型, 编号, 是否属于集合)，不是最近坐标。
  - `get_ray_hit(self, origin, direction, *, boundary=False)` 返回最近拓扑单元或 None；边界模式可命中未选中的边/点。
  - `get_topology(self)` 导出带标记、帧及邻接关系的快照；坐标/帧射线为精确 Fraction。
  - `interior(self)` 返回相对于二维平面的内部。
  - `closure(self)` 返回闭包。
  - `boundary(self)` 返回拓扑边界本身，可保留比面更低维的集合。

<a id="sindre_cgal-planar_optimization"></a>

## sindre_cgal.planar_optimization

[源码与参数说明](../../src/sindre_cgal/planar_optimization.py)

- `get_maximum_inscribed_polygon(points, k, *, objective='area')` 返回凸包上面积或周长最大的 k 边形，有序输出原始点行号。
- `get_largest_empty_rectangle(points, bounds)` 返回给定轴对齐区域内最大的轴对齐空矩形，点可落在边界上。
- 类 `EmptyRectangle2` 固定轴对齐边界内可动态更新的最大空矩形。
  - `__init__(self, bounds)`
  - `insert(self, point)` 插入一个障碍点，重复点/边界点返回 False，域外点报错。
  - `remove(self, point)` 移除一个障碍点，未存储的点返回 False。
  - `clear(self)` 清空障碍点，保留包围盒。
  - `get_points(self)` 返回当下的障碍点，按原生 x/y 字典序排列。
  - `get_largest_rectangle(self, *, return_support=False)` 返回最大空矩形及可选的左、下、右、上四个原生支撑点。

<a id="sindre_cgal-planar_point_set"></a>

## sindre_cgal.planar_point_set

[源码与参数说明](../../src/sindre_cgal/planar_point_set.py)

- 类 `PlanarPointSet` 管理二维点并重复查询闭域、精确点位及原生近邻。
  - `__init__(self, points)`
  - `insert(self, points)` 插入 (M,2) 坐标，返回 M 个新分配的 int32 行号。
  - `remove(self, ids)` 删除一维整数编号数组；重复、未知或已删除的编号均拒绝。
  - `get_points_in_triangle(self, corners)` 返回 (3,2) 非退化三角形内的排序 int32 行号，包含边界，允许任一绕序。
  - `get_points_in_box(self, lower, upper)` 返回正面积轴对齐矩形内的排序 int32 行号，包含边界。
  - `get_points_in_circle(self, center, radius)` 返回闭圆内的排序 int32 行号；零半径等价于精确查找圆心。
  - `get_point_ids(self, point)` 返回与坐标精确相等的全部有效编号，不作容差吸附。
  - `get_nearest_point(self, point)` 查任意二维坐标的最近几何点并返回其全部编号；平距择一。
  - `get_nearest_site(self, point_id)` 查指定有效编号之外的最近几何点，不计查询点的重复编号。
  - `get_k_nearest_points(self, point, k)` 返回 (offsets, ids)，每组是一个最近几何点的全部有效编号。
  - `get_k_nearest_sites(self, point_id, k)` 按已有有效编号查 k 个近邻，计入查询点本身；返回分组 CSR。

<a id="sindre_cgal-planar_polygons"></a>

## sindre_cgal.planar_polygons

[源码与参数说明](../../src/sindre_cgal/planar_polygons.py)

- `repair_polygon(ring, *, rule='even_odd')` 修复自交二维轮廓，返回 [[外环, 孔, ...], ...]，不重复首点。
- `repair_polygon_region(polygon, *, rule='even_odd')` 修复单个带孔面域 [外环, 孔, ...]，允许交叉或自交输入。
- `repair_polygon_regions(polygons, *, rule='even_odd')` 修复多组二维轮廓，返回 [[外环, 孔, ...], ...]。
- `polygon_boolean(left, right, *, operation)` 计算两个多面域的并、交、差或异或。
- `minkowski_sum(left, right, *, method='reduced_convolution', decomposition=None, right_decomposition=None)` 计算两个二维面域的 Minkowski 和，各输入为 [外环, 孔, ...]。
- `is_y_monotone_polygon(ring)` 判断简单无孔二维环是否对 y 轴单调，返回布尔值。
- `partition_polygon(ring, *, method='convex')` 把无孔简单环分成凸片或 y 单调片，返回各片的原始顶点行号。
- `is_valid_polygon_partition(ring, pieces, *, kind='general')` 原生验证普通、凸或 y 单调分区，允许输入顺序和片绕序改变。
- `get_visibility_polygon(polygon, query, *, method='triangular_expansion')` 返回查询点在带孔面域中的正则可见域，输出逆时针 Nx2 外环。
- `polygon_point_relation(polygons, points)` 批量查询点相对于有限二维面域并集的位置。

<a id="sindre_cgal-planar_segments"></a>

## sindre_cgal.planar_segments

[源码与参数说明](../../src/sindre_cgal/planar_segments.py)

- `has_segment_intersections(segments, *, include_shared_endpoints=False)` 用扫描线判定任意一对线段相交；默认不计两端点恰好相接。
- `get_segment_intersection_points(segments, *, include_endpoints=False)` 返回 N×2 精确扫描得到的事件点；默认省略仅共享端点。
- `split_segments_at_intersections(segments, *, keep_overlaps=False)` 在交点及重叠边界处切分，返回 N×2×2 线段，无来源索引。
- `snap_round_segments(segments, pixel_size, *, iterated=True, integer_grid=False)` 将每条线段变为穿过像素中心的折线，列表顺序与输入线段一致。

<a id="sindre_cgal-planar_sets"></a>

## sindre_cgal.planar_sets

[源码与参数说明](../../src/sindre_cgal/planar_sets.py)

- 类 `PlanarPolygonSet` 可持久修改的原生二维正则线性集合，可计算和表示无界补集。
  - `__init__(self, sources=(), *, aggregate='union')`
  - `apply(self, other, *, operation)` 就地更新本集合；other 不变。
  - `insert_disjoint(self, polygon)` 直接插入确定无交的多边形；接触边界或内部重叠均拒绝。
  - `complement(self)` 就地计算原生正则补集，保留无界分量。
  - `clear(self)` 重置为空集。
  - `get_relation(self, other)` 集合内部有交/仅接触/分离分别返回 +1/0/-1。
  - `get_point_relations(self, points)` 按每点返回 +1 内部、0 边界、-1 外部。
  - `locate(self, point)` 返回包含点的原生分量 [外环, 孔, ...]，不存在则返回 None。
  - `get_components(self)` 返回独立分量快照 [[外环, 孔, ...], ...]，无界分量外环为 None。
- `connect_polygon_holes(polygon)` 用原生零宽连接线把孔环并入一条边界游走；不填孔，可重复顶点。
- `circular_polygon_boolean(left, right, *, operation)` 对解析圆弧和线段围成的有界多区域做二维正则布尔。

<a id="sindre_cgal-planar_visibility"></a>

## sindre_cgal.planar_visibility

[源码与参数说明](../../src/sindre_cgal/planar_visibility.py)

- 类 `PlanarVisibilitySession` 构建一次精确排列/原生求解器，再重复查询。
  - `__init__(self, polygon, *, method='triangular_expansion', regularized=True)`
  - `from_segments(cls, segments, *, method='triangular_expansion', regularized=True)` 从 (N,4) 线段排列构造会话，允许自触而非横跨的重复边界游走。
  - `query(self, point, *, incoming=None)` 返回 (逆时针视域外环, 针状线段 (N,2,2))。

<a id="sindre_cgal-point_distance_bounds"></a>

## sindre_cgal.point_distance_bounds

[源码与参数说明](../../src/sindre_cgal/point_distance_bounds.py)

- `get_point_distance_bounds(left, right)` 返回逐点欧氏距离的最窄 float64 闭区间 [..., 2]，与坐标同单位。
- `compare_point_distances(left, right, radius)` 精确比较逐点欧氏距离与有限非负半径，返回 int8 的 -1、0、+1。

<a id="sindre_cgal-point_generators"></a>

## sindre_cgal.point_generators

[源码与参数说明](../../src/sindre_cgal/point_generators.py)

- `get_random_points(count, *, dimension=3, domain='cube', size=1.0, seed=0)` 返回以原点为中心的原生随机样点。
- `get_regular_grid(count, *, dimension=3, half_extent=1.0)` 在原生规则网格按 CGAL 顺序取前 count 点，单点位于最小角。
- `get_segment_points(endpoints, count, *, regular=False, seed=0)` 二维/三维段随机点；二维可选等间隔，含端点且不改变原数组。
- `get_random_polygon(count, *, mode='simple', radius=1.0, seed=0)` 原生二维凸点集、简单多边形或圆盘样本凸包。
- `get_perturbed_points(points, x_epsilon, y_epsilon=None, *, seed=0)` 以各轴半宽独立扰动二维点，保留原行顺序。
- `get_random_selection(points, count, *, seed=0)` 有放回抽取输入行，返回 (selected, indices)。
- `get_random_collinear_points(points, count, *, seed=0)` 二维各样点在两随机输入点的连线上，两点可相同。

<a id="sindre_cgal-point_geometry"></a>

## sindre_cgal.point_geometry

[源码与参数说明](../../src/sindre_cgal/point_geometry.py)

- `convex_hull_indices(points, *, method='auto')` 返回点集凸包，不复制顶点，支持二维和三维坐标。
- `get_convex_hull_chain(points, *, upper=False)` 返回凸包的一条链：下链从最左点开始，上链从最右点开始，均不含终点。
- `get_convex_hull_jarvis_arc(points, start, stop)` 返回原生逆时针 Jarvis 弧 [start, stop)，同起终点返回完整环。
- `get_convex_hull_graham_scan(points)` 原生 Graham–Andrew 有序扫描，输入严格字典序正向或反向，结果不含末点。
- `get_planar_extreme_indices(points)` 按北、南、西、东返回原生方向极点。水平/垂直并列按另一坐标决定。
- `is_strongly_convex_polygon(points, *, clockwise=False)` 判断按给定绕序的原生强凸性，拒绝重复首点和共线冗余点。
- `coplanar_hull_indices(points)` 返回三维共面点集的开口凸包三角面。
- `tetrahedralize_points(points, *, weights=None)` 返回原始点索引构成的正向四面体，仅用于无边界约束的点集。
- `get_spherical_delaunay(points, *, center=(0, 0, 0), radius=1.0)` 将三维输入沿径向投到指定球面，返回 (投影点, 实面, 补拓扑面)。
- `get_periodic_delaunay(points, *, period=1.0, origin=None)` 正方形或立方体周期域上的 Delaunay，返回 (原行号, 每角整数偏移)。

<a id="sindre_cgal-point_metrics"></a>

## sindre_cgal.point_metrics

[源码与参数说明](../../src/sindre_cgal/point_metrics.py)

- 类 `MetricPointKDTree` CGAL 多维点索引，所有度量共用一棵树，保留原行号与重复坐标。
  - `__init__(self, points)`
  - `get_neighbors(self, points, k, *, order=2.0, weights=None, farthest=False)` 返回 (索引, 距离)，距离为 (sum(w*\|x−q\|**p))**(1/p)。
  - `get_box_neighbors(self, lower, upper, k, *, farthest=False)` 返回到每个轴对齐闭盒的 L1 距离；盒内点距离为零。
  - `get_sphere_neighbors(self, centers, radii, k, *, farthest=False)` 返回 CGAL 球参考得分 max(\|\|p−c\|\|²−r²,0)，不是到球面的距离。

<a id="sindre_cgal-point_orthtree"></a>

## sindre_cgal.point_orthtree

[源码与参数说明](../../src/sindre_cgal/point_orthtree.py)

- `partition_points(points, *, max_depth=10, max_points=20)` 按格子容量分区，返回 (bounds, parent, children, point_leaf)。
- 类 `PointOrthtree` 保存二维或三维点集的树，以便重复定位、邻居和叶格查询。
  - `__init__(self, points, *, max_depth=10, max_points=20, graded=False)`
  - `get_partition(self)` 返回新建的 (bounds, parent, children, point_leaf) 数组。
  - `locate(self, points)` 定位 (M,D) 查询点所在叶，根格外或空树返回 -1。
  - `get_knn(self, point, k)` 返回 (原点行号, 平方距离)；距离递增，并列项不保证取舍或顺序。
  - `get_in_radius(self, point, radius)` 返回开球内全部邻居，严格小于 radius（相切不计），同 get_knn 格式。
  - `get_knn_in_radius(self, point, k, radius)` 返回开球内至多 k 个最近点，同 get_knn 格式。
  - `get_intersected_leaves(self, point, radius)` 返回与闭球相交的叶编号（含相切及空叶），按编号升序。
- `partition_mesh_faces(vertices, faces, *, max_depth=8, max_faces=20, min_extent=0.0)` 分区三角网格，返回 (bounds, parent, children, offsets, face_indices)。

<a id="sindre_cgal-pointset_scales"></a>

## sindre_cgal.pointset_scales

[源码与参数说明](../../src/sindre_cgal/pointset_scales.py)

- `get_average_point_spacing(points, neighbors=6)` 返回 CGAL 的全局平均欧氏邻距，单位与坐标相同。
- `get_local_point_scales(points, queries=None)` 返回查询位置的 (估计邻居数, 局部半径) 原生 CGAL 数组。
- `get_global_point_scales(points)` 返回 (全局邻居数, 全局半径)，单位分别为点数和原坐标长度。

<a id="sindre_cgal-polygon_gluings"></a>

## sindre_cgal.polygon_gluings

[源码与参数说明](../../src/sindre_cgal/polygon_gluings.py)

- 类 `GluedPolygonTopology` 侧边和整体拓扑；所有索引/计数为 int32。
- `analyze_polygon_edge_gluings(side_counts, pairings=None)` 按需反向粘接抽象多边形的侧边，返回商曲面拓扑。

<a id="sindre_cgal-polygon_mesh_connectivity"></a>

## sindre_cgal.polygon_mesh_connectivity

[源码与参数说明](../../src/sindre_cgal/polygon_mesh_connectivity.py)

- 类 `PolygonMeshConnectivity` 整型半边表、输入面环对照、顶点出边扇区。
- `get_polygon_mesh_connectivity(vertices, face_offsets, face_vertices)` 查询三角面与任意多边形面混合网格的半边、面环、顶点扇区。

<a id="sindre_cgal-polygon_properties"></a>

## sindre_cgal.polygon_properties

[源码与参数说明](../../src/sindre_cgal/polygon_properties.py)

- `get_polygon_extreme_indices(ring, *, projection=None)` 返回左、右、顶、底四个顶点的原始输入行号（int64）。
- `are_polygon_rings_cyclically_equal(first, second, *, projection=None)` 比较闭环的有序顶点，仅允许循环改变起点，不反向也不容差匹配。
- `get_projected_polygon_properties(ring, *, projection)` 在 xy、xz 或 yz 平面计算三维环的简单性、凸性、有向面积与绕序。
- `classify_points_in_projected_polygon(ring, queries, *, projection, classification='bounded')` 在指定轴平面上对三维查询点分类；非简单/面积为零的投影不能分类。

<a id="sindre_cgal-polygon_queries"></a>

## sindre_cgal.polygon_queries

[源码与参数说明](../../src/sindre_cgal/polygon_queries.py)

- 类 `PolygonProperties` 二维闭环简单性、凸性、有向面积与方向。
- `get_polygon_properties(ring)` 返回无孔二维闭环属性；内部使用 CGAL 精确算术。
- `classify_points_in_polygon(ring, queries, *, classification='bounded')` 对简单无孔闭环批量分类；原查询行序返回内 +1、边界 0、外 -1。
- `get_convex_hull_indices_2(points)` 返回二维点集凸包的原始行号，从字典序最小点逆时针排列。

<a id="sindre_cgal-polyhedral_facet_split"></a>

## sindre_cgal.polyhedral_facet_split

[源码与参数说明](../../src/sindre_cgal/polyhedral_facet_split.py)

- `split_polyhedral_facet(vertices, face_offsets, face_vertices, facet_id, endpoint_a, endpoint_b)` 返回新面的 CSR 偏移、角点索引和各面的原始行号。

<a id="sindre_cgal-polylines"></a>

## sindre_cgal.polylines

[源码与参数说明](../../src/sindre_cgal/polylines.py)

- `simplify_polylines(polylines: List[PointsList], threshold: float) -> List[NDArray]` Simplify multiple polylines using Douglas-Peucker algorithm.
- `simplify_polyline(polyline: PointsList, threshold: float) -> NDArray` Simplify a single polyline using Douglas-Peucker algorithm.
- `closest_points_on_polyline(query_points: PointsList, polyline: PointsList) -> NDArray` Find closest points on a polyline for a batch of query points.
- 类 `PlanarPolylineSimplifier` 用原生共享约束三角剖分连续简化，历史随同一对象保留。
  - `__init__(self, polylines, *, closed=False, protected_vertices=None)`
  - `get_polylines(self)` 返回当前拓扑简化后的折线或环，不重复闭环的首点。
  - `get_constraint_history(self)` 读取 CGAL 当前保留的约束点序列，包含可用于重复简化的原点。
  - `simplify(self, tolerance, *, target_vertex_count=None, target_vertex_ratio=None, constraint=None, cost='squared', hybrid_scale=1.0, keep_history=True)` 简化所有约束或指定约束，返回当前全部折线。
- `simplify_planar_polylines(polylines, tolerance, *, closed=False, target_vertex_count=None, target_vertex_ratio=None, constraint=None, cost='squared', hybrid_scale=1.0, protected_vertices=None)` 联合简化 (Ni,2) 折线，保留端点、交会及不同折线的拓扑。
- `simplify_planar_polygon_with_holes(polygon, tolerance, *, target_vertex_count=None, target_vertex_ratio=None, cost='squared', hybrid_scale=1.0, protected_vertices=None)` 简化 [外环,孔,...]，保持每个孔与外环的关联；不接受无效面域。
- `is_frechet_distance_larger(left, right, threshold)` 判定两条 2 至 6 维有序折线的连续 Fréchet 距离是否大于阈值。
- `get_frechet_distance_interval(left, right, *, error)` 返回包含连续 Fréchet 距离的 [下界, 上界]，宽度不超过 error。
- 类 `FrechetCurveIndex` 可重复查询的 CGAL 序贯 Fréchet 邻居索引。
  - `__init__(self, curves)`
  - `get_close_curves(self, query, threshold)` 返回距离 ≤ threshold 的原始曲线编号（升序），包含阈值等号。

<a id="sindre_cgal-polynomial_algorithms"></a>

## sindre_cgal.polynomial_algorithms

[源码与参数说明](../../src/sindre_cgal/polynomial_algorithms.py)

- `get_polynomial_gcd(left, right)` 返回两个一元多项式的首一最大公因子；系数由常数项起排列。
- `get_polynomial_resultant(left, right)` 返回两个一元多项式的精确结式，结果为 fractions.Fraction。
- `square_free_decompose(coefficients)` 返回 (leading, factors, multiplicities)，满足 leading * ∏ factors[i]**multiplicities[i]。

<a id="sindre_cgal-polynomial_modes"></a>

## sindre_cgal.polynomial_modes

[源码与参数说明](../../src/sindre_cgal/polynomial_modes.py)

- 类 `ExactPolynomial` 精确 1–3 变量多项式。稠密系数各轴按幂递增，稀疏以幂元组作键。
  - `__init__(self, coefficients, *, dimension=None)`
  - `dimension(self)`
  - `get_terms(self)` 复制返回非零系数的稀疏字典。
  - `get_coefficient(self, powers)` 按完整幂元组读取系数。缺少的幂返回 Fraction(0)。
  - `get_degree(self, axis=None)` 返回总次数或指定变量次数；恒零多项式返回 -1。
  - `permute_variables(self, order)` 重新命名变量。order 依次给出每个原变量的新轴号。
  - `evaluate(self, point, *, homogeneous=None)` 精确求值。提供 homogeneous 时计算齐次化后的值，不作有理除法。
  - `substitute(self, values)` 部分代入变量。保留原变量维度，已代入的变量指数变为 0。
  - `transform(self, method, axis=-1, value=0)` 变量平移、缩放、反转或幂位移，method 为 translate/scale/invert/shift。
  - `divide(self, divisor)` 仅支持整除；不整除则报错，不丢弃余数。
  - `pseudo_divide(self, divisor)` 返回 (quotient, remainder, multiplier)，满足 multiplier*self=divisor*quotient+remainder。
  - `get_content(self, axis=-1)` 以指定变量看作一元多项式，返回其系数公因子，允许非零常倍数。
  - `get_subresultants(self, other, *, axis=-1, mode='polynomials')` CGAL 原生子结式、主系数或协因子序列。axis 移到最后，其他变量保持相对顺序。
  - `get_sturm_habicht(self, *, axis=-1, mode='polynomials')` CGAL 原生 Sturm–Habicht 普通/协因子/主系数序列，所选轴移到最后。

<a id="sindre_cgal-projection"></a>

## sindre_cgal.projection

[源码与参数说明](../../src/sindre_cgal/projection.py)

- `project_mesh_on_mesh(mesh_source: VerticesFaces, mesh_target: VerticesFaces) -> VerticesFaces` Project mesh_source vertices onto mesh_target surface.
- `pull_mesh_on_mesh(mesh_source: VerticesFaces, mesh_target: VerticesFaces) -> VerticesFaces` Pull mesh_source vertices onto mesh_target surface using mesh_source normals.
- `project_points_on_mesh(points: list[list[float]], mesh: VerticesFaces) -> list[list[float]]` Project points onto a mesh by closest perpendicular distance.
- `pull_points_on_mesh(points: list[list[float]], normals: list[list[float]], mesh: VerticesFaces) -> list[list[float]]` Pull points onto a mesh surface using ray-mesh intersection along normal vectors.

<a id="sindre_cgal-quadratic_program"></a>

## sindre_cgal.quadratic_program

[源码与参数说明](../../src/sindre_cgal/quadratic_program.py)

- 类 `QuadraticProgramSolution` 持有已求解的原生证书；可用另一个模型复验，不重新求解。
  - `__init__(self, native)`
  - `get_result(self)` 返回可序列化结果。所有数值/证书以 Fraction 表示，不转 float64。
- 类 `QuadraticProgram` 静态数值模型：最小化 0.5*x'H*x + linear'x + constant，满足 A*x rel b。
  - `__init__(self, linear, A=None, b=None, *, hessian=None, relations=None, lower=None, upper=None, nonnegative=False, constant=0.0)`
  - `solve(self, *, pricing='bland')` 选择 bland、dantzig、partial_dantzig、filtered_dantzig、
  - `verify(self, solution)` 用当前模型复验同模式的活证书，而不是比较两次计算的布尔结论。
- `solve_quadratic_program(linear, A=None, b=None, *, pricing='bland', **model_options)` 一次性求解并返回独立于原生句柄的结果；可用于隔离进程池。

<a id="sindre_cgal-reconstruction"></a>

## sindre_cgal.reconstruction

[源码与参数说明](../../src/sindre_cgal/reconstruction.py)

- `advancing_front_surface_reconstruction(points, *, radius_ratio_bound=5.0, beta=0.52)` 从无须法线的点集重建三角曲面，返回 (M,3) 原始顶点行索引。
- `scale_space_surface_reconstruction(points, *, iterations=2, smoothing_radius=None, max_edge_length=0.0, radius_ratio_bound=5.0, beta=0.52, mesher='advancing_front', alpha_radius=None, force_manifold=False, smoother='weighted_pca', jet_neighbors=None, return_shells=False, border_angle=None)` 对带噪点云进行尺度空间重建，返回平滑后的 (N,3) 坐标与 (M,3) 面索引。
- `poisson_surface_reconstruction(points: Union[list[Point], FloatNx3], normals: Union[list[Vector], FloatNx3], sm_angle: float=20.0, sm_radius: float=30.0, sm_distance: float=0.375) -> Tuple[FloatNx3, IntNx3]` Reconstruct a surface from a point cloud using the Poisson surface reconstruction algorithm.
- `pointset_outlier_removal(points: Union[list[Point], FloatNx3], nnnbrs: int=10, radius: float=1.0, *, max_remove_percent: float=100.0, neighbor_radius=None) -> FloatNx3` Remove outliers from a point cloud using the point set outlier removal algorithm.
- `pointset_reduction(points: Union[list[Point], FloatNx3], spacing: float=2, *, min_points_per_cell=1, return_indices=False) -> FloatNx3` 按格子取原始代表点；可按最小占用过滤稀疏格。
- `get_pointset_hierarchy_indices(points, *, cluster_size=10, maximum_variation=1.0 / 3.0)` 按局部密度和表面变化自适应降采样，返回递增的原始 int32 行号。
- `get_pointset_poisson_indices(points, *, target_count, dimension=2, maximum_radius=None, progressive=False)` 通过 CGAL Poisson 消除选择定量原始点，返回 int32 原行号。
- `pointset_wlop_regularization(points, *, retain_percentage=20.0, neighbor_radius=None, iterations=35, require_uniform_sampling=False)` 按 WLOP 对无向点云降采样并去噪，返回新的 (M,3) float64 坐标。
- `pointset_bilateral_smoothing(points, normals, *, neighbors=12, neighbor_radius=None, sharpness_angle=30.0, iterations=1)` 按局部法线方向做双边去噪，返回同顺序的 (points, normals) 两个 (N,3) 数组。
- `pointset_edge_aware_upsampling(points, normals, *, target_count, neighbor_radius=None, sharpness_angle=30.0, edge_sensitivity=1.0)` 利用已定向法线做保边上采样，返回 (points, normals) 两个 (target_count,3) 数组。
- `pointset_smoothing(points: Union[list[Point], FloatNx3], neighbors: int=8, iterations: int=1, *, neighbor_radius=None, degree_fitting=2, degree_monge=2) -> FloatNx3` 以 Jet 局部曲面投影去噪，保持点数和顺序。
- `pointset_normal_estimation(points: Union[list[Point], FloatNx3], neighbors: int=8, erase: bool=False, *, method='pca', offset_radius=None, convolution_radius=None, convolution_k=None, neighbor_radius=None, degree_fitting=2) -> Tuple[FloatNx3, FloatNx3]` 估计点云法线并用最小生成树统一方向。
- `get_pointset_random_indices(points, *, removed_percentage)` CGAL 原生随机删除百分比，返回按原输入顺序排列的保留行号。
- `get_pointset_clusters(points, *, neighbor_radius=None, return_adjacencies=False, attraction_factor=2.0)` 以半径连通关系标记每个原始点；返回 int32 标签。
- `orient_pointset_normals_mst(points, normals, *, neighbors=8, neighbor_radius=None, seed_indices=None)` 定向已有法线，返回原始行顺序的 (normals, oriented_mask)。
- `orient_pointset_normals_scanline(points, normals, *, scanline_ids=None, scan_angles=None)` 按原始扫描顺序定向法线，返回同顺序的单位法线。
- `structure_pointset_planes(points, normals, planes, plane_indices, *, epsilon, attraction_factor=3.0)` 按已有平面分组进行原生结构化采样，可生成分面、边和角的点。
- `get_pointset_vcm(points, *, offset_radius, convolution_radius=None, convolution_k=None)` 返回逐点 Voronoi 协方差的 6 个上三角系数 (xx,xy,xz,yy,yz,zz)。
- `get_pointset_vcm_feature_edges(covariances, *, threshold)` 由 (N,6) Voronoi 协方差和原生特征边谱比阈值返回布尔掩码。

<a id="sindre_cgal-repair"></a>

## sindre_cgal.repair

[源码与参数说明](../../src/sindre_cgal/repair.py)

- `get_self_intersections(vertices, faces)` 返回 (K, 2) 原始面索引，退化面按 CGAL 约定为 (i,i)。
- `has_self_intersections(vertices, faces)` 判断三角面集合是否存在自相交或退化面。
- `autorefine(vertices, faces, *, iterations=5, grid_size=23, snap=True)` 精确切分并迭代舍入；失败抛异常，不保证输出水密或流形。
- `alpha_wrap(vertices, faces, *, alpha, offset)` 重建无自相交水密外壳，允许改变原始拓扑、边界及表面位置。
- `alpha_wrap_points(points, *, alpha, offset)` 包裹非空 (N, 3) 点集，返回无自相交的水密三角网格。
- `clean_triangle_soup(vertices, faces, *, require_same_orientation=True)` 合并坐标完全一致的顶点，移除退化面、重复面及孤立点。
- `orient_triangle_soup(vertices, faces)` 返回绕序一致的面索引，不改顶点或输入数组。
- `detach_nonmanifold_triangle_soup(vertices, faces)` 复制非流形顶点，返回新顶点、三角面及逐顶点来源索引。
- `has_volume_boundary(vertices, faces)` 判断现有绕序是否围成有效的 CGAL 体域，不修改输入。
- `repair_almost_degenerate_faces(vertices, faces, *, face_indices=None, cap_threshold=-0.939692621, needle_threshold=4.0, collapse_length_threshold=0.0, flip_triangle_height_threshold=0.0)` 按 CGAL 的帽形和针形规则修复接近退化的三角面。
- `stitch_mesh_border_pairs(vertices, faces, pairs)` 仅缝合显式给出的边界半边对，返回 (顶点, 三角面, 实际缝合对数)。

<a id="sindre_cgal-rounded_offsets_2"></a>

## sindre_cgal.rounded_offsets_2

[源码与参数说明](../../src/sindre_cgal/rounded_offsets_2.py)

- 类 `RoundedOffsetLoop` 环由统一的有向边数据表示。
- `approximated_disk_offset(polygon, radius, *, error_bound, method='convolution')` 用 CGAL 有误差界的圆盘偏移扩大 [外环, 孔, ...]，保留圆弧。
- `approximated_disk_inset(ring, radius, *, error_bound)` 用 CGAL 有误差界的圆盘内缩缩小无孔简单环；格式同圆盘偏移。
- `exact_disk_offset(polygon, radius, *, method='convolution')` 精确解析圆盘外偏移 [外环, 孔, ...]，以直线及圆弧表示。
- `exact_disk_inset(ring, radius)` 精确解析圆盘内缩一个无孔简单环，保留多个分量和凹角圆弧。

<a id="sindre_cgal-segment_arrangement"></a>

## sindre_cgal.segment_arrangement

[源码与参数说明](../../src/sindre_cgal/segment_arrangement.py)

- 类 `SegmentArrangementGeometry` 排列图的坐标和整型连接表。
- 类 `SegmentArrangement2` 从 (N,2,2) 线段建立原生 CGAL 二维排列。
  - `__init__(self, segments)`
  - `get_geometry(self)` 返回顶点、全半边、面数量、边界环和源线段 CSR。
  - `locate(self, xy)` 返回 (locations, offsets, source_ids)，形状分别 (N,2)、(N+1,)、一维。

<a id="sindre_cgal-segment_delaunay"></a>

## sindre_cgal.segment_delaunay

[源码与参数说明](../../src/sindre_cgal/segment_delaunay.py)

- 类 `SegmentDelaunayGraph2` 构建可重复查询的点/线段图，输入点 (N,2)、线段 (M,2,2)。
  - `__init__(self, points=None, segments=None, *, metric='euclidean', intersections=False)`
  - `get_sites(self)` 返回 (sites, offsets, sources)，按站点行号对齐的坐标和压缩来源索引。
  - `get_edges(self)` 返回图站点间 (E,2) 的排序去重邻接，不返回对偶边曲线或长度。
  - `get_nearest(self, queries)` 返回各查询点的最近图站点行号；等距由 CGAL 选择，空图返回 -1。
  - `is_valid(self)` 执行原生 CGAL 图拓扑及几何有效性检查。
  - `get_voronoi(self)` L∞ 图直接返回 (对偶站点, 类型, CSR 节点偏移, 节点 XY, 两端方向)。
  - `get_voronoi_topology(self)` 当前无交欧氏图的 CGAL 点/线段 Voronoi 拓扑，不重复建输入图。

<a id="sindre_cgal-segment_envelope"></a>

## sindre_cgal.segment_envelope

[源码与参数说明](../../src/sindre_cgal/segment_envelope.py)

- `get_segment_envelope(segments, *, side='lower')` 返回 (intervals, events, interval_offsets, interval_ids, event_offsets, event_ids)。

<a id="sindre_cgal-segmentation"></a>

## sindre_cgal.segmentation

[源码与参数说明](../../src/sindre_cgal/segmentation.py)

- `get_shape_diameter(mesh, *, rays=25, cone_angle=120.0, normalized=True, allow_open=False, return_range=False)` 返回朝外封闭曲面的逐面形状直径，用输入面的原始顺序。
- `postprocess_shape_diameter(mesh, scores, *, return_range=False)` 只清理已有的逐面原始 SDF，不发射射线。
- `segment_mesh(mesh, *, scores=None, clusters=None, smoothing=0.26, output_cluster_ids=False)` 按形状直径切分曲面，返回逐面分区标签及实际分区数量。

<a id="sindre_cgal-shape_detection"></a>

## sindre_cgal.shape_detection

[源码与参数说明](../../src/sindre_cgal/shape_detection.py)

- `detect_pointset_planes(points, normals, *, max_distance, neighbors=12, max_angle=20.0, min_region_size=10, sort_seeds=True, neighbor_radius=None)` 以 CGAL 近邻区域增长找平面，返回 (labels, planes)。
- `detect_mesh_planes(mesh, *, max_distance, max_angle=25.0, min_region_size=1)` 按三角面的共边邻域拟合平面，返回 (labels, planes)。

<a id="sindre_cgal-shape_ransac"></a>

## sindre_cgal.shape_ransac

[源码与参数说明](../../src/sindre_cgal/shape_ransac.py)

- 类 `PlaneModel` 单位法向和平面常数；方程为 normal · x + offset = 0。
- 类 `SphereModel` 球心与半径，使用原坐标单位。
- 类 `CylinderModel` 圆柱轴上的一点、单位方向和半径；轴的正负方向等价。
- 类 `ConeModel` 锥顶、从锥顶指向锥体的轴向、轴线至锥面半角（弧度）。
- 类 `TorusModel` 环心、单位对称轴、主半径和管半径。
- 类 `RansacCancelledError` 协作式停止，不包含任何部分检测结果。
- 类 `RansacCancellation` 单进程取消令牌。请求不撤销；需要继续检测时用新令牌。
  - `__init__(self)`
  - `supports_threaded_cancellation(self)` 此构建是否可在并行 Python 线程请求检测停止。
  - `request_cancel(self)` 请求检测停止；下一检查点由原生求解器安全清理。
  - `get_status(self)` 返回请求状态、调用是否活跃、已分配点比例、已到达的检查点数。
- `detect_pointset_shapes_ransac(points, normals, *, epsilon, cluster_epsilon, min_points=10, normal_angle=25.0, probability=0.05, models=('plane', 'sphere', 'cylinder', 'cone', 'torus'), seed=0, query_points=None, cancel=None)` 返回 (labels, models)，标签按原始点行序排列，-1 表示未分配。
- 类 `PreparedRansac` 在固定点云、法向、形状族与种子上复用 CGAL 八叉树。
  - `__init__(self, points, normals, *, models=('plane', 'sphere', 'cylinder', 'cone', 'torus'), seed=0)`
  - `detect(self, *, epsilon, cluster_epsilon, min_points=10, normal_angle=25.0, probability=0.05, query_points=None, cancel=None)` 在共享八叉树上运行一轮检测；输出同一次性入口。
  - `get_diagnostics(self)` 返回是否持有可用索引、原生预处理次数、完成轮数及输入点数。

<a id="sindre_cgal-shape_region_modes"></a>

## sindre_cgal.shape_region_modes

[源码与参数说明](../../src/sindre_cgal/shape_region_modes.py)

- `detect_pointset_regions(points, normals, *, primitive, max_distance, neighbors=12, max_angle=20.0, min_region_size=10, sort_seeds=True, seed_indices=None, radius_range=None, neighbor_radius=None)` 区域增长返回原始点标签与基元参数，未分配点标签为 -1。
- `get_pointset_plane_fit_statistics(points, normals, *, neighbors=12)` 返回 (种子质量顺序, 平均距离, 平均法线偏差角)。
- `detect_mesh_planar_regions(mesh, *, max_distance, max_angle=25.0, min_region_size=1, fit='least_squares', sort_by='fit', face_normals=None)` 按共边邻域增长平面，返回原始面标签和 (a,b,c,d) 单位平面系数。
- `get_mesh_region_boundaries(mesh, labels, *, edges=None)` 返回连接不同区域的原始无向顶点对，按字典序排列。
- `detect_segmentset_lines(vertices, segments, *, max_distance, max_angle=25.0, min_region_size=1, fit='least_squares', sort_by='fit', seed_indices=None)` 按共享端点增长线段区域，返回原始段标签与 (a,b,c) 直线。

<a id="sindre_cgal-shape_regularization"></a>

## sindre_cgal.shape_regularization

[源码与参数说明](../../src/sindre_cgal/shape_regularization.py)

- `regularize_planes(points, planes, labels, *, parallel=True, orthogonal=False, coplanar=True, symmetry_axis=None, max_angle=10.0, max_offset=0.01)` 正规化已拟合的三维平面关系，返回同顺序 (M,4) 系数。
- `regularize_contour_2d(contour, *, max_offset, closed=True, method='multiple', max_angle=10.0, min_edge_length=0.0, directions=None, adjust_directions=True)` 正规化二维有序轮廓的近似平行、正交与共线关系，返回 (K,2) 浮点坐标。
- `get_contour_direction_count(contour, *, closed=True, method='multiple', max_angle=10.0, min_edge_length=0.0, directions=None, adjust_directions=True)` 读取原生主方向个数，不生成或合并轮廓。
- `orient_contour_edge(contour, edge_index, *, closed=True, method='multiple', max_angle=10.0, min_edge_length=0.0, directions=None, adjust_directions=True)` 只应用某条轮廓边的原生方向约束，返回该边的两个新端点。
- `regularize_segments_2d(segments, *, mode, max_change, groups=None)` 用 CGAL 规整角度或平行线段偏移；保留每条线段的原始行序。
- `get_segment_groups_2d(segments, *, relation, max_angle=5.0, max_offset=0.5, preserve_order=False)` 按 parallel/orthogonal/collinear 分组，返回原始线段号的数组列表。
- `get_unique_segments_2d(segments, *, max_angle=5.0, max_offset=0.5, preserve_order=False)` 将近共线组规整为原生代表线段，返回 (M,2,2)，不承诺沿用端点。
- `get_segment_neighbors_2d(segments, *, groups=None)` 返回每条线段中点的 Delaunay 邻居原始行号，按组隔离。

<a id="sindre_cgal-simplex_sampling"></a>

## sindre_cgal.simplex_sampling

[源码与参数说明](../../src/sindre_cgal/simplex_sampling.py)

- `sample_triangle_mesh(vertices, faces, count, *, seed=0)` 按面积在二维三角形或三维三角面上均匀、有放回地采样。
- `sample_tetrahedral_mesh(vertices, tetrahedra, count, *, seed=0)` 按绝对体积在四面体内均匀、有放回地采样。
- `sample_triangle_soup(vertices, triangles, count, *, seed=0)` CGAL 原生按面积从三角汤取点。保留重复三角计量，不返回面号。
- `sample_graph_edges(vertices, edges, count, *, seed=0)` CGAL 原生按边长在三维图边上取点。
- `sample_tetrahedral_mesh_boundary(vertices, tetrahedra, count, *, seed=0)` CGAL 原生按面积取四面体体网格外边界，剔除双侧共享面。

<a id="sindre_cgal-simplification"></a>

## sindre_cgal.simplification

[源码与参数说明](../../src/sindre_cgal/simplification.py)

- `simplify_mesh(mesh, edge_ratio=None, *, target_face_count=None, preserve_boundary=True, feature_edges=None, target_edge_count=None, face_ratio=None, max_edge_length=None, strict_stop=False, policy='lindstrom_turk', lindstrom_turk_weights=None, normals=None, line_weight=None, discontinuity_multiplier=None, relaxed_order=False, envelope_distance=None, preserve_normals=True, placement_distance=None)` 按指定停止条件折叠边，返回重新编号的 (vertices, faces)。

<a id="sindre_cgal-skeletonization"></a>

## sindre_cgal.skeletonization

[源码与参数说明](../../src/sindre_cgal/skeletonization.py)

- `get_mesh_skeleton_graph(mesh: VerticesFaces, *, max_iterations: int=500, area_variation_factor: float=0.0001, quality_speed_tradeoff=None, is_medially_centered=None, medially_centered_speed_tradeoff=None, min_edge_length=None, max_triangle_angle=None) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]` 返回骨架点 (K,3)、索引边 (L,2) 和逐骨架点的原顶点索引。
- 类 `SkeletonizationSolver` 在同一个原生 CGAL 平均曲率流对象上执行独立阶段。
  - `__init__(self, mesh, *, max_iterations=500, area_variation_factor=0.0001, quality_speed_tradeoff=0.1, is_medially_centered=True, medially_centered_speed_tradeoff=0.2, min_edge_length=None, max_triangle_angle=110.0)`
  - `set_fixed_vertices(self, fixed_vertex_indices)` 在重网格前固定原始顶点；仅用于后续几何收缩与中间曲面。
  - `contract_geometry(self)` 执行一次原生几何收缩，不进行边坍缩、拆面或退化处理。
  - `contract(self)` 执行一次完整的原生收缩、局部重网格及退化检测。
  - `collapse_edges(self)` 独立执行原生短边坍缩并返回坍缩数量。
  - `split_faces(self)` 独立执行原生大角度拆面并返回拆分数量。
  - `detect_degeneracies(self)` 独立执行退化检测，返回原生新增固定顶点数量。
  - `contract_until_convergence(self)` 执行原生迭代直至收敛或达到最大迭代数；不允许手工固定点。
  - `get_meso_skeleton(self)` 返回新复制的中间三角曲面和逐顶点原始行号映射。
  - `get_skeleton_graph(self)` 从当前中间曲面提取索引骨架图，不额外执行收缩。
- `mesh_skeleton(mesh: VerticesFaces) -> PolylinesNumpySkeleton` 以原有的端点坐标列表返回曲线骨架的边。
- `mesh_skeleton_with_mapping(mesh: VerticesFaces) -> tuple[PolylinesNumpySkeleton, SkeletonVertexMapping]` 以原有格式返回各骨架边的端点坐标及对应原顶点索引。

<a id="sindre_cgal-skin_surface"></a>

## sindre_cgal.skin_surface

[源码与参数说明](../../src/sindre_cgal/skin_surface.py)

- `generate_skin_surface(centers, weights, *, shrink_factor=0.5, grow_balls=True, subdivisions=0, max_faces=300000)` 从 (N,3) 球心及 N 个正平方半径生成 Skin Surface。

<a id="sindre_cgal-slicer"></a>

## sindre_cgal.slicer

[源码与参数说明](../../src/sindre_cgal/slicer.py)

- `slice_mesh_planes(mesh: VerticesFaces, planes: list[Plane]) -> PolylinesNumpy` Slice a mesh by a list of planes.

<a id="sindre_cgal-solid_minkowski"></a>

## sindre_cgal.solid_minkowski

[源码与参数说明](../../src/sindre_cgal/solid_minkowski.py)

- `get_minkowski_sum(left, right)` 接受两个一致朝外的闭合三角壳，返回和体的顶点/三角面数组。
- 类 `NefSet` 用于有界集合与 Minkowski 的标准精确核；不能与 SpatialNefSet 混算。
  - `__init__(self, native)`
  - `empty(cls)` 返回有界核的空集。
  - `from_mesh(cls, mesh, *, open_surface=False)` 从三角网格建立闭体或显式开放曲面；嵌套闭壳按奇偶建立空腔。
  - `from_points(cls, points)` 构造一个或多个精确有限点。
  - `from_segment(cls, first, last)` 构造由两个不同点界定的闭线段。
  - `from_facet(cls, points)` 构造非退化、无孔、共面的凸单面集合。
  - `is_empty(self)`
  - `is_simple(self)`
  - `is_valid(self)`
  - `has_volume(self)`
  - `locate(self, points)` 返回逐点 (实际是否选中, SNC 维度 0–3)。
  - `contains(self, points)`
  - `clip_plane(self, coefficients, *, selection='closed')` 使用原生单独平面算法裁剪正侧；也可只交于平面或保留严格正侧。
  - `to_polygon_mesh(self, *, triangulate=True)` 导出精确集合的多壳边界几何；输出不编码开闭标记。
  - `interior(self)` 取得三维内部；普通体的结果不含外壳。
  - `closure(self)`
  - `boundary(self)`
  - `regularization(self)`
  - `minkowski_sum(self, other)` 返回原生精确和集，不修改输入，也不强制输出单一闭壳或闭包。

<a id="sindre_cgal-sorted_pair_sums"></a>

## sindre_cgal.sorted_pair_sums

[源码与参数说明](../../src/sindre_cgal/sorted_pair_sums.py)

- `get_pair_sum_lower_bound(left, right, threshold)` 返回不小于阈值的最小 a[i]+b[j] 及原始索引 (sum, i, j)。

<a id="sindre_cgal-spanners"></a>

## sindre_cgal.spanners

[源码与参数说明](../../src/sindre_cgal/spanners.py)

- `get_cone_graph(points, *, method='theta', cones=6, direction=(1, 0), selection='all', directed=False, exact=False)` 返回原始点行号的边 (M, 2) 及其 float64 欧氏长度 (M,)。
- `get_cone_boundaries(cones, *, direction=(1, 0), exact=False, return_intervals=False)` 从 direction 起按逆时针返回 CGAL 原生锥边界的单位方向 (N, 2)。

<a id="sindre_cgal-spatial"></a>

## sindre_cgal.spatial

[源码与参数说明](../../src/sindre_cgal/spatial.py)

- 类 `TriangleAABBTree` 复制三角形数据并建立 AABB 树，可重复查询，允许开口网格。
  - `__init__(self, vertices, faces, *, accelerate_distances=True, distance_samples=None)` 默认构建距离辅助树；可关闭，或以选定面角作为自定义采样。
  - `get_closest_points(self, points, *, hints=None)` 返回最近点 (N,3)、面号 (N,) 和平方距离 (N,)；等距时不保证选中哪一面。
  - `get_segment_intersections(self, start, end, *, return_geometry=False)` 返回每条有限线段命中的原始面，按面号升序排列。
  - `get_all_ray_intersections(self, origins, through)` 返回每条正向无限射线命中的原始面号和坐标。
  - `get_first_ray_intersections(self, origins, through, *, skip_face_indices=None)` 按输入顺序返回正向无限射线的最近交点。
  - `get_any_ray_intersections(self, origins, through, *, return_geometry=False)` 每条射线返回任意命中的原始面号，未命中返回 None。
- 类 `PointKDTree` 索引三维离散样本，支持多次查询，重复坐标保留各自的原点号。
  - `__init__(self, points)`
  - `get_neighbors(self, points, k, *, farthest=False, epsilon=0.0)` 批量返回邻居索引和平方距离；默认精确查询，并列时按原点号排序。
  - `iter_neighbors(self, point, *, farthest=False)` 按需逐项返回单个查询点的 (原点号, 平方距离)，无需预设 k。
  - `get_points_in_radius(self, center, radius, *, epsilon=0.0)` 返回闭球内的原点索引，按原输入顺序排列。
  - `get_points_in_box(self, lower, upper, *, epsilon=0.0)` 返回闭合轴对齐盒内的原点索引，按原输入顺序排列。
  - `get_any_point_in_radius(self, center, radius, *, epsilon=0.0)` 闭球内找到任一点即返回原点号；未命中返回 None，不保证最近。
  - `get_any_point_in_box(self, lower, upper, *, epsilon=0.0)` 闭盒内找到任一点即返回原点号；未命中返回 None，不保证最小点号。
- 类 `ClosedMeshClassifier` 可复用的封闭三角网格点分类器；按壳层奇偶规则判定。
  - `__init__(self, vertices, faces)`
  - `classify(self, points)` 按输入点顺序返回标签：1 内部、0 边界、-1 外部。
- `get_mesh_hausdorff_distance(mesh_a, mesh_b, *, error_bound, symmetric=True)` 在指定绝对误差界内估计三角面之间的 Hausdorff 距离。
- `is_mesh_hausdorff_distance_larger(mesh_a, mesh_b, *, distance_bound, error_bound, symmetric=True)` 使用 CGAL 原生判定两张三角表面的有界误差距离是否超过阈值。
- 类 `SegmentAABBTree2` 索引二维线段，重复线段保留原有编号。端点为两个 (N, 2) 数组。
  - `__init__(self, start, end)`
  - `get_segment_intersections(self, start, end)` 逐条返回命中的原始零基编号，升序排列。端点接触和共线重叠均算命中。

<a id="sindre_cgal-spatial_nef"></a>

## sindre_cgal.spatial_nef

[源码与参数说明](../../src/sindre_cgal/spatial_nef.py)

- 类 `NefVertexSphere` Nef 顶点附近的原生球面方向集，持有原集合快照。
  - `__init__(self, native)`
  - `locate(self, directions)` 按非零方向返回 (是否属于, 球面分划维数 0–2)。不需要归一化方向。
  - `contains(self, directions)` 按原生球面方向标记返回逐方向布尔向量。
- 类 `SpatialNefSet` 原生三维 Nef 集合。按输入 float64 的精确二进制有理值计算。
  - `__init__(self, native)`
  - `empty(cls)` 构造空集。
  - `complete(cls)` 构造全集。
  - `from_halfspace(cls, coefficients, *, closed=True)` 构造 a*x+b*y+c*z+d >= 0（或 > 0）的无界半空间。
  - `from_mesh(cls, mesh, *, open_surface=False)` 从原生三角网格构造有限精确集合。
  - `from_polygon(cls, vertices)` 构造闭合边界的有限共面多边形集合，支持凹边界，不添加三维体积。
  - `from_points(cls, points)` 构造有限的精确点集合；允许空集合与重复点。
  - `from_segment(cls, first, last)` 从两个不同点构造闭线段集合。
  - `from_polylines(cls, polylines)` 从边链构造线集合；暂不接收重复点、相交或重叠线段。
  - `is_valid(self)` 核查 CGAL SNC 分划的组合结构。
  - `is_simple(self)` 判断原生边/顶点是否满足 CGAL 的简单、二流形转换条件。
  - `is_empty(self)`
  - `is_space(self)`
  - `clip_plane(self, coefficients, *, selection='closed')` 保留平面正侧、严格正侧或仅平面，选择 closed / open / plane。
  - `affine(self, matrix)` 按 (3,4) 仿射矩阵计算精确像，不修改自己；拒绝奇异矩阵。
  - `get_vertex_sphere_map(self, vertex)` 返回确切 SNC 顶点的局部球面方向集，不把几何面或边内部当顶点。
  - `to_mesh(self)` 输出一个封闭、简单、有限壳的多边形数组；开放选择先显式闭包。
  - `to_polygon_mesh(self, *, triangulate=False)` 导出可表达成网格的有界面，保留多个面壳并按需三角化。
  - `locate(self, points)` 返回 (included, dimension)，逐行标记成员及所在 SNC 分划的 0–3 维。
  - `contains(self, points)` 按实际集合（而非闭包）判断，返回逐点布尔值。
  - `interior(self)` 返回相对于三维环境的内部。
  - `closure(self)` 返回集合的闭包。
  - `boundary(self)` 返回集合的拓扑边界。
  - `regularization(self)` 返回内部的闭包；明确移除独立低维片。

<a id="sindre_cgal-spatial_sorting"></a>

## sindre_cgal.spatial_sorting

[源码与参数说明](../../src/sindre_cgal/spatial_sorting.py)

- `get_spatial_sort_order(points, *, method='hilbert', pivot='median', hilbert_threshold=None, multiscale_threshold=None, ratio=None)` 返回二维或三维点的原始行号排列；重复、退化轴均可保留。
- `get_spatial_sort_order_nd(points, *, method='hilbert', pivot='median', hilbert_threshold=None, multiscale_threshold=None, ratio=None)` 采用原生运行时维数的 Hilbert / 多尺度排序，支持 1..12 维。
- `get_spherical_spatial_sort_order(points, *, center=(0.0, 0.0, 0.0), squared_radius=1.0, method='hilbert', pivot='median', hilbert_threshold=None, multiscale_threshold=None, ratio=None)` 在给定球面上排序并保留原行号。不会将不在球上的点投影至球面。

<a id="sindre_cgal-sphere_envelope"></a>

## sindre_cgal.sphere_envelope

[源码与参数说明](../../src/sindre_cgal/sphere_envelope.py)

- 类 `SphereEnvelopeProjection` 原生 XY 投影拓扑及几何，面 0 是无穷外面。
- 类 `SphereEnvelope3` 以 CGAL 圆锥 traits 按 z 求球面上下包络，而非离散网格包络。
  - `__init__(self, spheres, *, upper=False)`
  - `evaluate(self, xy)` 返回 (z,dimension,offsets,source_ids)，无覆盖时 z=NaN、维数=-1。
  - `get_projected_geometry(self)` 每边为 (start,end,left_face,right_face)，不将曲边替换为弦。

<a id="sindre_cgal-spherical_intersections"></a>

## sindre_cgal.spherical_intersections

[源码与参数说明](../../src/sindre_cgal/spherical_intersections.py)

- `intersect_spheres(first, second)` 返回 (points, circles, coincident)，球面为 (cx,cy,cz,r)，r>0。
- `intersect_plane_sphere(plane, sphere)` 返回 (points, circles)，结果格式与两球面相同但没有重合状态。
- `intersect_line_sphere(line, sphere, *, segment=False)` 返回 (points, multiplicities)，相切点重数为 2。
- `intersect_circle_sphere(circle, sphere)` 返回 (points, multiplicities, contained)，整圆在球面上时 contained=True。

<a id="sindre_cgal-spherical_kernel"></a>

## sindre_cgal.spherical_kernel

[源码与参数说明](../../src/sindre_cgal/spherical_kernel.py)

- `intersect(first, second, third=None)` 返回带类型及重数的原生精确几何，不把重合结果转为离散点。
- `get_circle_type(circle, sphere)` 返回 normal、threaded、polar、bipolar 原生分类。
- `compare_theta(first, second, sphere)` 原生经度比较，不接受极点或偏离参考球的点。
- `compare_z_at_theta(point, arc, sphere)` 给定有效经度时比较点和 θ 单调弧的 z 高度。
- `compare_z_to_right(first, second, point, sphere, *, left=False)` 在共用精确点的左或右经度一侧比较两条 θ 单调弧。

<a id="sindre_cgal-spherical_nef"></a>

## sindre_cgal.spherical_nef

[源码与参数说明](../../src/sindre_cgal/spherical_nef.py)

- 类 `SphericalNefSet` 保留方向正负的精确球面集合，不做浮点归一化。
  - `__init__(self, native)`
  - `empty(cls)` 构造空的球面集合。
  - `sphere(cls)` 构造完整球面，不包括三维内部。
  - `from_hemisphere(cls, normal, *, closed=True)` 构造法向量点积为正的一侧；closed=True 包含分界大圆。
  - `from_point(cls, direction)` 直接构造只包含一个方向的球面集合。
  - `from_arcs(cls, arcs, *, normals=None, closed=True)` 叠置球面弧，仅选择弧集合，不选择球面区域。
  - `from_polygon(cls, vertices, *, normals=None, closed=True)` 构造沿简单有向大圆弧环行进时左侧的区域。
  - `interior(self)` 返回球面的相对内部。
  - `closure(self)` 返回球面闭包。
  - `boundary(self)` 返回独立的拓扑边界集合，保留真实半环、边和点。
  - `regularization(self)` 返回内部的闭包；不修改原集合。
  - `is_empty(self)` 判断球面集合是否为空，孤立点不算空。
  - `is_sphere(self)` 仅全集为 True，即使只少一个球面点也是 False。
  - `contains(self, directions)` 按集合成员资格（而非闭包）返回一维布尔数组。
  - `get_location(self, direction)` 返回 (球面单元类型, 在球图内的编号, 是否选中)。
  - `get_sphere_map(self)` 返回球图快照；有向法线和顶点均为精确原始齐次整数。

<a id="sindre_cgal-spherical_triangulation"></a>

## sindre_cgal.spherical_triangulation

[源码与参数说明](../../src/sindre_cgal/spherical_triangulation.py)

- 类 `SphericalTopology` 球面面、邻接、幽灵面及边类型的独立快照。
- 类 `SphericalArc` CGAL 球面圆弧：起终点、圆心、支撑平面法向及半径。
- 类 `SphericalDelaunay` 保留可变的原生剖分与稳定站点号。
  - `__init__(self, points, *, center=(0, 0, 0), radius=1, mode='projected')`
  - `get_dimension(self)` 返回 CGAL 球面仿射维数：空集 -2、单点 -1、两点 0、圆 1、完整 2。
  - `get_vertices(self)` 返回 (稳定编号, 世界坐标)；删除后编号不会重新分配。
  - `get_topology(self)` 返回三角面、邻接、边及分类：边类型 0 实边、1 轮廓、2 幽灵。
  - `get_location(self, point)` 返回 (类别, 原生局部槽位, 面顶点号)；精确命中为 vertex，过近点单列。
  - `insert(self, point)` 原生插入一点；精确重复返回已存在编号，过近点报错。
  - `remove(self, vertex_id)` 删除站点，使用原生球面更新而不是重建点集。
  - `is_valid(self)` 检查当前原生球面拓扑及 Delaunay 属性。
  - `get_dual_chord(self, first, second)` 返回原生欧氏三维对偶弦两端坐标。
  - `get_dual_arc(self, first, second)` 返回原生球面 Voronoi 边；重合或对径端点时不存在唯一支撑圆。
  - `get_primal_arc(self, first, second)` 返回原生球面实边或轮廓边的圆弧，不把弦冒充弧。
  - `get_conflicts(self, point)` 对假设新站点返回 (冲突面, 腔边界边)，查询后清除原生临时标记。
  - `get_voronoi_vertex(self, face, *, on_sphere=True)` 默认返回原生球面 Voronoi 顶点，on_sphere=False 返回欧氏三维对偶点。

<a id="sindre_cgal-straight_skeleton_2"></a>

## sindre_cgal.straight_skeleton_2

[源码与参数说明](../../src/sindre_cgal/straight_skeleton_2.py)

- `graph_from_skeleton_data(points: VerticesNumpy, indices: IntNx1, edges: IntNx2, edge_types: IntNx1) -> Graph` Create a graph from the skeleton data.
- `interior_straight_skeleton(points, as_graph=True) -> Union[Graph, Tuple[VerticesNumpy, IntNx1, IntNx2, IntNx1]]` Compute the skeleton of a 2D polygon.
- `interior_straight_skeleton_with_holes(points, holes, as_graph=True) -> Union[Graph, Tuple[VerticesNumpy, IntNx1, IntNx2, IntNx1]]` Compute the skeleton of a 2D polygon with holes.
- `offset_polygon(points, offset) -> list[Polygon]` Compute the offset from a 2D polygon.
- `offset_polygon_with_holes(points, holes, offset) -> list[Tuple[Polygon, list[Polygon]]]` Compute the offset from a 2D polygon with holes.
- `weighted_offset_polygon(points, offset, weights) -> list[Polygon]` Compute the offset from a 2D polygon with weights.
- `extrude(points, holes=None, weights=None, angles=None, maximum_height=None, *, downward=False) -> Tuple[Mesh, List[Line]]` Extrude a 2D polygon into a closed 3D roof mesh using the straight skeleton.
- 类 `StraightSkeleton2` 原生可复用二维直骨架；无 max_offset 时建内骨架，有时建外骨架。
  - `__init__(self, points, holes=(), *, weights=None, max_offset=None)`
  - `get_component_count(self)` 内骨架仅一个；外骨架的 0 号含人工框，后续分量各对应一个洞。
  - `get_graph(self, *, component=0, as_graph=True)` 导出指定原生有限骨架分量，支持现有 Graph 或 (点, 编号, 边, 边型)。
  - `get_offsets(self, offset)` 重复读取同一原生骨架的偏移轮廓，返回 [[外环, 孔, ...], ...]。
- `weighted_offset_polygon_with_holes(points, holes, offset, weights)` 按非均匀真实边权做带孔原生偏移，正值向内、负值向外，返回 NumPy 分组。
- `get_outer_frame_margin(points, offset, *, weights=None)` 返回 CGAL 的外框最小安全余量；不可表示时返回 None。
- `arrange_offset_rings(rings)` 按原生绕向和包含关系将有效偏移环归组：逆时针外环、顺时针孔。

<a id="sindre_cgal-streamlines"></a>

## sindre_cgal.streamlines

[源码与参数说明](../../src/sindre_cgal/streamlines.py)

- 类 `StreamlineStop` 沿种子每个方向的停止原因。
- `trace_streamlines(field, seeds, *, origin=(0, 0), spacing=(1, 1), step=None, max_steps=1024, direction='both', integrator='rk2')` 从种子追踪流线，返回 (list_of_polylines, stop_codes)。
- `trace_irregular_streamlines(sample_points, vectors, seeds, *, step, max_steps=1024, direction='both', integrator='rk2')` 对散布在平面的 3–250,000 个采样点追踪流线，返回 (折线列表, 两列停因)。
- `place_streamlines(field, *, separation, saturation_ratio=1.6, step=None, sample_points=None, origin=(0, 0), spacing=(1, 1), integrator='rk2', max_trials=1000000)` 自动布线，返回 CGAL Stream_lines_2 在向量场中的 2D 折线列表。

<a id="sindre_cgal-subdivision"></a>

## sindre_cgal.subdivision

[源码与参数说明](../../src/sindre_cgal/subdivision.py)

- `mesh_subdivide_catmull_clark(mesh: tuple[Sequence, Sequence[Sequence[int]] | np.ndarray], k=1, *, preserve_geometry: bool=False) -> tuple[np.ndarray, np.ndarray | list[list[int]]]` Subdivide a mesh with the Catmull Clark scheme.
- `mesh_subdivide_loop(mesh: VerticesFaces, k=1, *, preserve_geometry: bool=False) -> VerticesFacesNumpy` Subdivide a mesh with the Loop scheme.
- `mesh_subdivide_sqrt3(mesh: VerticesFaces, k=1) -> VerticesFacesNumpy` Subdivide a mesh with the Sqrt3 scheme.
- `mesh_subdivide_doo_sabin(mesh, k=1)` 用 CGAL Doo–Sabin DQQ 对多边形网格细分，返回顶点及逐面变长索引。

<a id="sindre_cgal-surface_approximation"></a>

## sindre_cgal.surface_approximation

[源码与参数说明](../../src/sindre_cgal/surface_approximation.py)

- 类 `SurfaceApproximation` 原面标签、代理法向、可选网格及提取状态。
- 类 `SurfaceApproximationDetails` 近似结果、原生拟合误差、平面、收敛证据和代理变更。
- `approximate_surface_vsa(mesh, *, max_proxies, iterations=20, min_error_drop=0.0, seeding='hierarchical', reconstruct=False, subdivision_ratio=5.0, optimize_anchors=True, error_metric='l21', seed_relaxations=5, allow_disconnected=False, convergence_threshold=None, convergence_interval=1, boundary_subdivision_ratio=None, relative_to_chord=False, with_dihedral_angle=False, optimize_boundary_anchors=None, pca_plane=False, edits=(), return_details=False, random_seed=None)` 以 CGAL Variational Shape Approximation 拟合三角曲面代理。

<a id="sindre_cgal-surface_cycle_topology"></a>

## sindre_cgal.surface_cycle_topology

[源码与参数说明](../../src/sindre_cgal/surface_cycle_topology.py)

- 类 `SurfacePath` 同一网格上的可编辑 CGAL 边路径；使用 SurfaceCycleTopology.make_path 创建。
  - `__init__(self, native)`
  - `get_vertices(self)` 返回原顶点行号的副本；空路径没有任何行，闭合路径最后一行重复首行。
  - `append(self, vertex)` 从当前末端添加一条网格边；空路径可先添加起点。
  - `extend(self, other)` 拼接同网格且起点等于当前末端的连续路径，不修改被拼接路径。
  - `reverse(self)` 原地反转路径方向，不改变三维网格。
  - `clear(self)` 移除路径边和起点，不销毁持有的网格。
  - `is_closed(self)` 判断路径首尾是否同点；单点恒等路径为闭合。
  - `is_simple(self)` 判断路径本身是否重复使用边或顶点，闭环首尾重复除外。
- 类 `SurfaceCycleTopology` 复用单个连通的定向流形三角网格拓扑。
  - `__init__(self, vertices, faces, *, allow_boundary=False)`
  - `make_path(self, vertices=())` 构造可追加、拼接和反转的原生路径，保持其所属网格的生命周期。
  - `is_contractible(self, cycle)` 判断闭合边路径能否连续收缩到一点，允许折返与重复经过边。
  - `are_freely_homotopic(self, first, second)` 在不固定起点的前提下判断两个闭合有向路径是否同伦。
  - `are_homotopic_with_fixed_endpoints(self, first, second)` 判断同起点同终点的两个边路径能否保持端点不动地互相变换。
  - `is_homotopic_to_simple_cycle(self, cycle)` 判断闭合路径的同伦类能否由简单环表示，不要求当前路径已简单。
  - `get_shortest_noncontractible_cycle(self, *, base_vertex=None, weights=None, return_cost=False)` 返回不可收缩环的原顶点行，首尾相同；不存在时返回空数组。
  - `get_face_width_cycle(self)` 返回面宽对应的 (原顶点行, 原面行) 圆周序列；无不可缩环时为空。
  - `get_random_walk(self, steps, *, seed=0)` 生成指定步数的原生随机边路径，不强制闭合；种子不影响全局随机状态。
  - `get_random_closed_walk(self, minimum_steps, *, seed=0, max_steps=None)` 生成至少 minimum_steps 的闭游走，允许重复边；到达上限仍未闭合会报错。

<a id="sindre_cgal-surface_differentials"></a>

## sindre_cgal.surface_differentials

[源码与参数说明](../../src/sindre_cgal/surface_differentials.py)

- `fit_surface_jet(points, normal, *, degree=2, order=2, return_pca=False)` 返回 (origin, frame, coefficients, condition_number)。

<a id="sindre_cgal-surface_ridges"></a>

## sindre_cgal.surface_ridges

[源码与参数说明](../../src/sindre_cgal/surface_ridges.py)

- 类 `RidgeType` CGAL 原生曲线类型，与返回的类型数组值对应。
- `get_surface_ridges(mesh, curvatures, extremalities, maximal_directions, minimal_directions, *, kind='max', ridge_tests=None)` 在带边界或封闭的有向流形三角网格上追踪 CGAL 脊线。
- 类 `UmbilicType` CGAL 原生脐点分类。
- `get_surface_umbilics(mesh, curvatures, maximal_directions, minimal_directions, *, patch_size=2.0)` 返回 (vertex_ids, points, types, offsets, edges) 的原生脐点结果。

<a id="sindre_cgal-tetrahedral_complex"></a>

## sindre_cgal.tetrahedral_complex

[源码与参数说明](../../src/sindre_cgal/tetrahedral_complex.py)

- `get_tetrahedral_incidence(vertices, cells)` 返回已有共形四面体网格的有向面、邻接和边星，不重建网格。

<a id="sindre_cgal-tetrahedral_remeshing"></a>

## sindre_cgal.tetrahedral_remeshing

[源码与参数说明](../../src/sindre_cgal/tetrahedral_remeshing.py)

- `remesh_tetrahedra(vertices, tetrahedra, target_edge_length=None, *, labels=None, iterations=1, remesh_boundaries=False, fixed_vertex_indices=None, selected_cell_indices=None, constrained_facets=None, constrained_edges=None, smooth_constrained_edges=False, sizing_field=None, sizing_from_mesh=False)` 等向重网格化已有体网格，返回 (顶点, 四面体, 材料编号)。

<a id="sindre_cgal-transport_reconstruction"></a>

## sindre_cgal.transport_reconstruction

[源码与参数说明](../../src/sindre_cgal/transport_reconstruction.py)

- `reconstruct_pointset_2d(points, *, masses=None, target_vertices=None, max_collapses=None, wasserstein_tolerance=None, relocation_steps=0, global_relocation_steps=0, random_sample_size=0, random_seed=None, use_flip=True, relevance=1.0)` 返回 (vertices, edges, isolated, source_rows, stats)；可表示开放曲线、点和分支。

<a id="sindre_cgal-triangle_envelope"></a>

## sindre_cgal.triangle_envelope

[源码与参数说明](../../src/sindre_cgal/triangle_envelope.py)

- 类 `EnvelopeProjection` XY 投影图的顶点、边邻接和源面索引。
- 类 `TriangleEnvelope3` 由一组三维三角形建立按 z 取极值的原生 CGAL 包络图。
  - `__init__(self, vertices, faces, *, upper=False, allow_vertical=False)`
  - `from_xy_monotone(cls, vertices, faces, *, segments=(), upper=False)` 使用 CGAL 的预分解入口，接收非垂直三角面及有 XY 投影的三维边。
  - `evaluate(self, xy)` 返回 (z, dimension, source_offsets, source_ids)。
  - `get_projected_geometry(self)` 二维顶点和每边 (start,end,left_face,right_face)，左/右依起止方向。
  - `get_projected_vertex_sources(self)` 返回 (offsets, source_ids)，顺序与投影图 vertices 一致。

<a id="sindre_cgal-triangulation"></a>

## sindre_cgal.triangulation

[源码与参数说明](../../src/sindre_cgal/triangulation.py)

- `delaunay_triangulation(points: list[Point]) -> FacesNumpy` Construct a Delaunay triangulation from a set of points.
- 类 `PlanarInsertionConflicts` 假设插点的原生冲突面、边界边及将被隐藏的原编号。-1 代表无穷顶点。
- 类 `PlanarPowerDual` 精确功率图的有限顶点与原生线段/射线/直线。
- 类 `PlanarDelaunay2` 可复用二维精确 Delaunay 定位，不改变坐标和原行号。
  - `__init__(self, points)`
  - `locate(self, queries)` 返回 (Q,4) 行 (类型, 三个原站点索引)，未使用索引为 -1。
  - `get_conflicts(self, point)` 假设插入一个点，返回原生冲突面和边界，不修改剖分。
- 类 `RegularTriangulation2` 原生精确二维正则剖分；权重和功率距离均为坐标单位的平方。
  - `__init__(self, points, weights)`
  - `get_geometry(self)` 返回 (三角面原站点编号, 所有可见站点编号)，低维无面。
  - `get_hidden_sites(self)` 列出参与原生剖分但没有可见功率单元的原站点编号。
  - `get_nearest_power_sites(self, queries)` 返回 (原站点编号, 平方距离减权重)；平局择一，空集 -1/NaN。
  - `get_conflicts(self, point, *, weight=0.0)` 假设插入加权点，返回冲突面、边界及会隐藏的顶点，不修改剖分。
  - `get_voronoi_topology(self)` 把当前原生正则剖分直接交给 CGAL 功率 Voronoi 适配器。
  - `get_power_dual(self)` 返回功率中心和未裁剪的原生对偶边。
- 类 `CDTConstraintHierarchy` 精确 CDT 的原始约束链和各子约束的源上下文。
- `get_cdt_constraint_hierarchy(boundary, points=None, holes=None, curves=None)` 按外环、孔、普通曲线的用户顺序返回实际 CDT 约束链。
- 类 `PlanarConformingMesher2` 逐步运行原生约束一致 Delaunay 或 Gabriel 细化，仅拆需要的约束边。
  - `__init__(self, boundary, points=None, holes=None, curves=None, *, criterion='delaunay')`
  - `get_criteria_status(self)` 返回原生 (一致 Delaunay, 一致 Gabriel) 判定。
- 类 `PlanarDelaunayRefiner2` 按原生最小角/最大边长条件逐步细化；不进行 Lloyd 优化。
  - `__init__(self, boundary, points=None, holes=None, curves=None, *, maxlength=None, min_angle=None, seeds=None, seed_mode=None)`
- `constrained_delaunay_triangulation(boundary: list[Point], points=None, holes=None, curves=None) -> VerticesFacesNumpy` 约束 Delaunay 三角剖分，自动精确拆分相交线约束。
- `conforming_delaunay_triangulation(boundary, points=None, holes=None, curves=None, *, criterion: str='delaunay') -> VerticesFacesNumpy` 保留外边界、孔环与普通线约束，必要时拆分约束边。
- `refined_delaunay_mesh(boundary, points=None, holes=None, curves=None, maxlength=None, is_optimized=False, *, min_angle: float | None=None) -> VerticesFacesNumpy` Construct a refined Delaunay mesh.

<a id="sindre_cgal-triangulation_3"></a>

## sindre_cgal.triangulation_3

[源码与参数说明](../../src/sindre_cgal/triangulation_3.py)

- 类 `BaseTriangulation3` 基础几何剖分，支持不保持 Delaunay 性质的原生局部修改。
  - `__init__(self, points)`
  - `get_location(self, point)` 定位单纯形；结果的 kind、vertex_ids 可查看，可用于一次原生已定位插入。
  - `insert(self, point)` 插入一点并返回编号；点已存在时返回原编号。
  - `insert_located(self, location)` 复用同一剖分未更改状态的原生定位，避免再次定位；过期定位报错。
  - `insert_outside(self, point)` 直接调用外侧插入：点必须在当前凸包或仿射包之外。
  - `flip_edge(self, first, second)` 尝试围绕有限边执行 3→2 原生翻转，几何不能翻转时返回 False。
  - `flip_facet(self, vertex_ids)` 尝试围绕有限面执行 2→3 原生翻转，几何不能翻转时返回 False。
  - `get_segment_cells(self, start, stop)` 返回按线段方向访问的四面体编号；无限顶点用 -1 表示。
  - `get_segment_simplices(self, start, stop)` 返回原生混合维度遍历，每行先是维度再是至多 4 个顶点号。
- 类 `FastTriangulation3` 只读的 CGAL Fast_location 层次剖分，可复用以加速反复三维查询。
  - `__init__(self, points)`
  - `get_location(self, point)` 通过层次结构返回 (类别, 顶点号)，两类外侧均为空顶点数组。
- 类 `DelaunayTriangulation3` 可更新的原生三维 Delaunay 剖分，内部几何精确，有限对偶输出为 float64。
  - `__init__(self, points)`
  - `insert(self, point)` 插入一点，重复坐标返回原编号。
  - `remove(self, vertex_id)` 删除一个有限站点；编号不会在下一次插入时被重用。
  - `move(self, vertex_id, point)` 移动一个有限站点并保留 ID，拒绝与其他站点重合。
  - `get_nearest_vertex(self, point)` 返回欧氏最近站点的 ID；空剖分返回 None，并列不保证固定顺序。
  - `get_circumsphere_side(self, cell, point)` 判断查询点在所给有限四面体外接球的内 (+1)、边界 (0) 或外 (-1)。
  - `get_circumcircle_side(self, facet, point)` 判断共面查询点相对给定有限面的外接圆的位置，返回 +1、0 或 -1。
  - `get_conflicts(self, point)` 返回 (冲突胞元, 腔边界面, 腔内面)，不插入查询点。
  - `get_dual_cell(self, cell)` 返回指定有限四面体的 Voronoi 顶点。
  - `get_dual_facet(self, facet)` 返回 (类别, 坐标)：point 为一点，segment 为两端，ray 为起点和方向。
- 类 `RegularTriangulation3` 可复用的带权正则剖分，权重单位为坐标单位的平方。
  - `__init__(self, points, weights)`
  - `get_hidden_vertices(self)` 返回当前隐藏的源站点 ID，不重排或丢弃这些站点。
  - `insert(self, point, weight)` 插入一个带权站点；无论可见或隐藏均返回固定 ID。
  - `remove(self, vertex_id)` 删除指定可见站点，之后 CGAL 自行重插受其遮蔽的站点。
  - `get_nearest_power_vertex(self, point)` 返回幂距离最小的可见 ID；空剖分返回 None。
  - `get_power_sphere_side(self, cell, point, weight=0)` 判定带权点相对有限四面体幂球的内 (+1)、边界 (0) 或外 (-1)。
  - `get_power_circle_side(self, facet, point, weight=0)` 判定共面带权点的圆侧，返回 +1、0 或 -1。
  - `get_power_segment_side(self, first, second, point, weight=0)` 在一维剖分上判定与当前有限边共线的带权点的幂侧。
  - `get_conflicts(self, point, weight=0)` 返回 (冲突胞元, 腔边界面, 腔内面)，不插入；隐藏查询可返回空腔。
  - `get_dual_cell(self, cell)` 返回指定有限四面体的 Laguerre 对偶点。
  - `get_dual_facet(self, facet)` 返回 (类别, 坐标)，与 Delaunay 面对偶采用同一结果约定。

<a id="sindre_cgal-triangulation_nd"></a>

## sindre_cgal.triangulation_nd

[源码与参数说明](../../src/sindre_cgal/triangulation_nd.py)

- 类 `NDCells` 单元、邻接行号和无限标志；-1 表示无限顶点或没有返回的邻接单元。
- 类 `NDLocation` 原生位置类别、精确命中的单纯形顶点及定位所在单元。
- 类 `TriangulationND` 普通几何剖分，不保证 Delaunay；可在合法单纯形和合法空腔内原生插入。
  - `__init__(self, points)`
  - `insert(self, point)` 添加一点，重复点返回原编号。
  - `get_containing_cell(self, point)` 仅使用普通原生定位返回附近单元中的原始顶点号。
  - `get_location(self, point)` 返回原生精确位置类别及单纯形、单元顶点。
  - `insert_in_simplex(self, point, vertex_ids)` 从验证过的有限单纯形相对内部插入一点。
  - `insert_outside(self, point)` 只使用原生凸包或仿射包外插入操作。
  - `insert_in_cavity(self, point, cell_rows)` 按当前有限单元行号选空腔，严格检查星形、连通、原有顶点与边界。
- 类 `DelaunayTriangulationND` 可更新的动态维欧氏 Delaunay 及真实冲突查询。
  - `__init__(self, points)`
  - `insert(self, point)` 在当前剖分中原生插入站点。
  - `remove(self, vertex_id)` 从当前 Delaunay 剖分中局部删除有限站点，其他号不变。
  - `get_location(self, point)` 原生定位及单纯形分类。
  - `get_conflicts(self, point)` 返回 (原生冲突单元, 腔边界面)，不插入。
- 类 `RegularTriangulationND` 动态维带权正则剖分，站点权重采用坐标单位的平方。
  - `__init__(self, points, weights)`
  - `insert(self, point, weight=0)` 插入一个带权站点，返回稳定编号，包括隐藏候选。
  - `insert_if_in_star(self, point, anchor, *, weight=0)` 调用原生指定星域内才插入的操作；不插入时返回 None。
  - `get_location(self, point, *, weight=0)` 返回原生带权位置类别和索引。
  - `get_conflicts(self, point, *, weight=0)` 查询原生功率冲突区和边界，不插入；被隐藏的候选没有腔。
  - `get_hidden_vertices(self)` 返回当前不在可见正则剖分里的原始站点编号。

<a id="sindre_cgal-types"></a>

## sindre_cgal.types

[源码与参数说明](../../src/sindre_cgal/types.py)

本模块提供类型别名等支撑，请参阅源码。


<a id="sindre_cgal-volume_meshing"></a>

## sindre_cgal.volume_meshing

[源码与参数说明](../../src/sindre_cgal/volume_meshing.py)

- `tetrahedralize_closed_surface(mesh, *, cell_size, facet_size=None, facet_distance=None, edge_size=None, facet_angle=25.0, cell_radius_edge_ratio=3.0, feature_angle=60.0, max_vertices=200000, seed=0, return_features=False)` 将一个外向、无自交的闭合三角壳体离散成三维四面体。

<a id="sindre_cgal-voronoi_2"></a>

## sindre_cgal.voronoi_2

[源码与参数说明](../../src/sindre_cgal/voronoi_2.py)

- 类 `VoronoiGeometry` 有限几何及原始站点的 NumPy 连接表。
- 类 `VoronoiDiagram2` 构建欧氏点站点 Voronoi 图，允许零个点或共线输入。
  - `__init__(self, points)`
  - `get_geometry(self)` 返回 VoronoiGeometry；坐标 float64，索引 int32。
  - `locate(self, queries)` 返回 (dimensions, offsets, site_ids)，查询全部等距最近代表站点。
- 类 `VoronoiTopology2` 原生 Voronoi 半边连接，可遍历区域环，无无穷远占位点。
- 类 `EditableVoronoi2` 原生支持插点的二维点站点 Voronoi 会话；删除不在 CGAL 此适配器合同中。
  - `__init__(self, points, *, policy='cached')`
  - `insert(self, point)` 通过原生适配器插点；返回新稳定站点 ID，重合点返回已有 ID。
  - `get_representatives(self)` 返回最初输入的重复点代表；后续插点编号直接由 insert 返回。
  - `get_topology(self)` 返回独立的原生 Voronoi 半边快照。
  - `locate(self, queries)` 返回与原接口同格式的 (位置维数, CSR 偏移, 原站点行号)。
  - `is_valid(self)` 执行原生适配器、对偶图及半边一致性验证。
