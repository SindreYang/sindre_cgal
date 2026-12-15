# Python API 签名

下列签名由当前发行源码生成。详细参数、拓扑前置条件和异常见链接内的函数文档。

- [sindre_cgal.algebraic_roots](#sindre_cgal-algebraic_roots)
- [sindre_cgal.alpha_shape](#sindre_cgal-alpha_shape)
- [sindre_cgal.alpha_wrapping](#sindre_cgal-alpha_wrapping)
- [sindre_cgal.apollonius](#sindre_cgal-apollonius)
- [sindre_cgal.barycentric_coordinates_3](#sindre_cgal-barycentric_coordinates_3)
- [sindre_cgal.bolza_triangulation](#sindre_cgal-bolza_triangulation)
- [sindre_cgal.booleans](#sindre_cgal-booleans)
- [sindre_cgal.box_index](#sindre_cgal-box_index)
- [sindre_cgal.box_intersection](#sindre_cgal-box_intersection)
- [sindre_cgal.canonical_hyperplanes](#sindre_cgal-canonical_hyperplanes)
- [sindre_cgal.circular_arrangement](#sindre_cgal-circular_arrangement)
- [sindre_cgal.circular_intersections](#sindre_cgal-circular_intersections)
- [sindre_cgal.constrained_tetrahedralization](#sindre_cgal-constrained_tetrahedralization)
- [sindre_cgal.convex_decomposition](#sindre_cgal-convex_decomposition)
- [sindre_cgal.convex_spherical_intersection](#sindre_cgal-convex_spherical_intersection)
- [sindre_cgal.deformation](#sindre_cgal-deformation)
- [sindre_cgal.edge_threshold_components](#sindre_cgal-edge_threshold_components)
- [sindre_cgal.furthest_delaunay_nd](#sindre_cgal-furthest_delaunay_nd)
- [sindre_cgal.generalized_polygon_gluings](#sindre_cgal-generalized_polygon_gluings)
- [sindre_cgal.geodesics](#sindre_cgal-geodesics)
- [sindre_cgal.geometry_classification](#sindre_cgal-geometry_classification)
- [sindre_cgal.geometry_primitives](#sindre_cgal-geometry_primitives)
- [sindre_cgal.geometry_weights](#sindre_cgal-geometry_weights)
- [sindre_cgal.halfedge_face_join](#sindre_cgal-halfedge_face_join)
- [sindre_cgal.halfspace_projection](#sindre_cgal-halfspace_projection)
- [sindre_cgal.hexahedral_complex](#sindre_cgal-hexahedral_complex)
- [sindre_cgal.high_dimensional_geometry](#sindre_cgal-high_dimensional_geometry)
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
- [sindre_cgal.measure](#sindre_cgal-measure)
- [sindre_cgal.mesh_angle_smoothing](#sindre_cgal-mesh_angle_smoothing)
- [sindre_cgal.mesh_clipping](#sindre_cgal-mesh_clipping)
- [sindre_cgal.mesh_hole_filling](#sindre_cgal-mesh_hole_filling)
- [sindre_cgal.mesh_seams](#sindre_cgal-mesh_seams)
- [sindre_cgal.meshing](#sindre_cgal-meshing)
- [sindre_cgal.parameterization](#sindre_cgal-parameterization)
- [sindre_cgal.periodic_regular](#sindre_cgal-periodic_regular)
- [sindre_cgal.periodic_volume_meshing](#sindre_cgal-periodic_volume_meshing)
- [sindre_cgal.planar_edge_flip](#sindre_cgal-planar_edge_flip)
- [sindre_cgal.planar_mold_casting](#sindre_cgal-planar_mold_casting)
- [sindre_cgal.planar_nef](#sindre_cgal-planar_nef)
- [sindre_cgal.planar_optimization](#sindre_cgal-planar_optimization)
- [sindre_cgal.planar_point_set](#sindre_cgal-planar_point_set)
- [sindre_cgal.planar_polygons](#sindre_cgal-planar_polygons)
- [sindre_cgal.planar_segments](#sindre_cgal-planar_segments)
- [sindre_cgal.point_distance_bounds](#sindre_cgal-point_distance_bounds)
- [sindre_cgal.point_geometry](#sindre_cgal-point_geometry)
- [sindre_cgal.point_orthtree](#sindre_cgal-point_orthtree)
- [sindre_cgal.pointset_scales](#sindre_cgal-pointset_scales)
- [sindre_cgal.polygon_gluings](#sindre_cgal-polygon_gluings)
- [sindre_cgal.polygon_mesh_connectivity](#sindre_cgal-polygon_mesh_connectivity)
- [sindre_cgal.polygon_queries](#sindre_cgal-polygon_queries)
- [sindre_cgal.polyhedral_facet_split](#sindre_cgal-polyhedral_facet_split)
- [sindre_cgal.polylines](#sindre_cgal-polylines)
- [sindre_cgal.polynomial_algorithms](#sindre_cgal-polynomial_algorithms)
- [sindre_cgal.projection](#sindre_cgal-projection)
- [sindre_cgal.reconstruction](#sindre_cgal-reconstruction)
- [sindre_cgal.repair](#sindre_cgal-repair)
- [sindre_cgal.rounded_offsets_2](#sindre_cgal-rounded_offsets_2)
- [sindre_cgal.segment_arrangement](#sindre_cgal-segment_arrangement)
- [sindre_cgal.segment_delaunay](#sindre_cgal-segment_delaunay)
- [sindre_cgal.segment_envelope](#sindre_cgal-segment_envelope)
- [sindre_cgal.segmentation](#sindre_cgal-segmentation)
- [sindre_cgal.shape_detection](#sindre_cgal-shape_detection)
- [sindre_cgal.shape_ransac](#sindre_cgal-shape_ransac)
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
- [sindre_cgal.spherical_intersections](#sindre_cgal-spherical_intersections)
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
- [sindre_cgal.types](#sindre_cgal-types)
- [sindre_cgal.volume_meshing](#sindre_cgal-volume_meshing)
- [sindre_cgal.voronoi_2](#sindre_cgal-voronoi_2)

<a id="sindre_cgal-algebraic_roots"></a>

## sindre_cgal.algebraic_roots

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/algebraic_roots.py)

- `get_real_root_intervals(coefficients)` 返回按实根严格升序排列的 (bounds, multiplicities)。

<a id="sindre_cgal-alpha_shape"></a>

## sindre_cgal.alpha_shape

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/alpha_shape.py)

- 类 `AlphaShape2D` 为 (N,2) 点集建立 Alpha Shape，可选同长度的有限幂权重。
  - `__init__(self, points, *, weights=None)`
  - `get_hidden_vertices(self)` 返回未进入正则三角剖分的原始点行号；非加权时为空。
  - `get_shape(self, alpha, *, regularized=True)` 返回 (faces, boundary_edges, singular_edges, isolated_vertices)。
  - `get_critical_alphas(self)` 返回原生 Alpha 谱的 float64 近似值，用于选取尺度。
- 类 `AlphaShape3D` 为非共面的 (N,3) 点集建立可复用的三维 Alpha Shape。
  - `__init__(self, points, *, weights=None)`
  - `get_hidden_vertices(self)` 返回被其他权重点遮蔽而未进入剖分的输入行号；非加权为空。
  - `get_shape(self, alpha, *, regularized=True)` 返回体四面体、朝外边界面、奇异面、奇异边和孤立点索引。
  - `get_critical_alphas(self)` 返回原生 Alpha 谱的 float64 近似值，用于选取尺度。

<a id="sindre_cgal-alpha_wrapping"></a>

## sindre_cgal.alpha_wrapping

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/alpha_wrapping.py)

- `alpha_wrap_2d(primitives, *, alpha, offset, cavity_points=None)` 包围二维点集、线段汤或三角形汤，返回 [[外环, 孔, ...], ...]。

<a id="sindre_cgal-apollonius"></a>

## sindre_cgal.apollonius

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/apollonius.py)

- 类 `ApolloniusGraph2` 构建二维加性有权站点的可复用 Apollonius 图。
  - `__init__(self, sites)`
  - `get_nearest(self, queries)` 输入 Mx2 查询点，返回长度 M 的 int32 原站点行号；空图返回 -1。
  - `get_edges(self)` 返回 CGAL 对偶图中排序去重的无向可见站点边，形状 (E, 2)。
  - `get_visible_indices(self)` 返回排序后的可见站点代表行号。
  - `get_hidden_indices(self)` 返回其余行号，包含几何隐藏站点与重复输入。

<a id="sindre_cgal-barycentric_coordinates_3"></a>

## sindre_cgal.barycentric_coordinates_3

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/barycentric_coordinates_3.py)

- `get_tetrahedron_barycentric_coordinates(tetrahedron, queries)` 对 (4,3) 非共面顶点及 (Q,3) 查询返回 (Q,4) 浮点权重。
- `get_polyhedron_barycentric_coordinates(mesh, queries, *, method='mean_value')` 返回 (Q,N) 权重，每列对应闭合三角笼的一个原始顶点。

<a id="sindre_cgal-bolza_triangulation"></a>

## sindre_cgal.bolza_triangulation

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/bolza_triangulation.py)

- 类 `BolzaTriangulation` 基本八边形内的顶点、闭合商曲面拓扑，以及每面的局部圆盘坐标。
- `get_bolza_delaunay(points)` 计算固定 Bolza 曲面上的周期剖分，使用原生 CGAL CORE 模块。

<a id="sindre_cgal-booleans"></a>

## sindre_cgal.booleans

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/booleans.py)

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

<a id="sindre_cgal-box_index"></a>

## sindre_cgal.box_index

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/box_index.py)

- 类 `BoxIndex` 静态 2D/3D/4D 包围盒分层线段树，用于多次点包含查询。
  - `__init__(self, boxes, *, topology='closed')`
  - `get_containing(self, points)` 返回 int32 的 (offsets, box_ids)，用 offsets 切分每个点的命中盒。

<a id="sindre_cgal-box_intersection"></a>

## sindre_cgal.box_intersection

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/box_intersection.py)

- `get_box_overlap_pairs(boxes, other=None, *, topology='closed')` 返回重叠盒对的原始行号，按字典序排列且无重复。

<a id="sindre_cgal-canonical_hyperplanes"></a>

## sindre_cgal.canonical_hyperplanes

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/canonical_hyperplanes.py)

- `get_hyperplane_keys(coefficients, *, oriented=False)` 将 Nx3 / Nx4 的隐式直线/平面系数化为本原大整数系数。

<a id="sindre_cgal-circular_arrangement"></a>

## sindre_cgal.circular_arrangement

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/circular_arrangement.py)

- 类 `CircularArrangementGeometry` 有向半边、圆弧几何与来源数组。
- 类 `CircularArrangement2` 构造混合线段和圆弧的排列，不对圆弧采样。
  - `__init__(self, segments=None, arcs=None)`
  - `get_geometry(self)` 返回有限顶点、完整半边连通、按无向边编号的曲线种类和来源。
  - `locate(self, xy)` 返回 (cells,offsets,source_ids)，cells 行为 (维数,编号)。

<a id="sindre_cgal-circular_intersections"></a>

## sindre_cgal.circular_intersections

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/circular_intersections.py)

- `intersect_circles(first, second)` 返回 (points, multiplicities, coincident)，圆为 (cx, cy, radius)。
- `intersect_line_circle(line, circle)` 返回 (points, multiplicities)；两点 (2,2) 定义无限直线，不裁到线段。
- `intersect_circular_arcs(first, second)` 返回 (points, multiplicities, overlapping_arcs)。

<a id="sindre_cgal-constrained_tetrahedralization"></a>

## sindre_cgal.constrained_tetrahedralization

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/constrained_tetrahedralization.py)

- `get_constrained_tetrahedralization(mesh)` 返回 CGAL 三维 PLC 共形约束剖分及原始面、点追溯。

<a id="sindre_cgal-convex_decomposition"></a>

## sindre_cgal.convex_decomposition

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/convex_decomposition.py)

- `decompose_convex_pieces(mesh)` 将一个封闭的有向三角壳分解为凸体列表，每项为 (vertices, faces)。

<a id="sindre_cgal-convex_spherical_intersection"></a>

## sindre_cgal.convex_spherical_intersection

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/convex_spherical_intersection.py)

- 类 `ConvexSphericalIntersection` 精确的原始整数射线以及供数值计算使用的近似单位向量。
- `intersect_convex_spherical_polygons(left, right)` 求单位球上两个严格凸闭多边形的全维交集。

<a id="sindre_cgal-deformation"></a>

## sindre_cgal.deformation

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/deformation.py)

- `deform_mesh(mesh, roi, controls, target_positions, *, method='spokes_and_rims', iterations=10, tolerance=0.0001)` 将控制点移到目标坐标，只允许 ROI 内顶点变动。

<a id="sindre_cgal-edge_threshold_components"></a>

## sindre_cgal.edge_threshold_components

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/edge_threshold_components.py)

- `get_edge_threshold_components(vertices, edges, radii)` 按距离阈值过滤原有无向边并返回 (labels, sizes)。

<a id="sindre_cgal-furthest_delaunay_nd"></a>

## sindre_cgal.furthest_delaunay_nd

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/furthest_delaunay_nd.py)

- `get_furthest_delaunay_triangulation(points)` 返回高维最远点 Delaunay 的 (cells, representatives)。

<a id="sindre_cgal-generalized_polygon_gluings"></a>

## sindre_cgal.generalized_polygon_gluings

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/generalized_polygon_gluings.py)

- 类 `GeneralizedPolygonTopology` 保持原始侧边号的商曲面拓扑和定向分类。
- `analyze_generalized_polygon_gluings(side_counts, pairings=None, *, same_direction=False)` 以 CGAL 广义映射粘接多边形，返回可定向性与曲面分类。

<a id="sindre_cgal-geodesics"></a>

## sindre_cgal.geodesics

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/geodesics.py)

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
  - `num_vertices(self) -> int` Number of vertices in the mesh.

<a id="sindre_cgal-geometry_classification"></a>

## sindre_cgal.geometry_classification

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/geometry_classification.py)

- `get_pointset_eigenfeatures(points, *, neighbors=12)` 返回每点三个升序的归一化局部协方差特征值，按输入行排列。
- 类 `GeometryRandomForest` 以 CGAL ETHZ 随机森林学习点或网格等几何元素的数值特征。
  - `__init__(self, features, labels, *, trees=25, max_depth=20)`
  - `get_classes(self)` 返回排序后的原始类别编号，也是预测概率的列顺序。
  - `predict(self, features)` 返回各行的原始类别编号；得分相同时优先较小编号。
  - `predict_proba(self, features)` 返回 (Q,C) 森林分类得分；每行和约为 1，不代表独立校准的置信度。

<a id="sindre_cgal-geometry_primitives"></a>

## sindre_cgal.geometry_primitives

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/geometry_primitives.py)

- `get_orientation(simplex)` 返回二维或三维单纯形的方向 -1、0、+1，支持任意前导批维。
- `get_circumball_side(simplex, query)` 外接圆或球的内部 +1、边界 0、外部 -1；与顶点绕序无关。
- `get_min_enclosing_ball(points)` 返回最小包围圆/球的 (center, radius)；允许重复点，不允许空输入。
- `get_min_bounding_rectangle(points)` 返回最小面积矩形的四个有序边界角点；要求非共线二维坐标。
- `fit_pointset_line(points)` 三维点拟合直线，返回 (centroid, unit_direction, fit_quality)。
- `fit_pointset_plane(points)` 三维点拟合平面，返回 (centroid, unit_normal, fit_quality)。
- `get_oriented_bounding_box(points)` 为非共面三维点返回接近最小体积的八个有序包围盒角点。
- `get_convex_hull_distance(left, right)` 计算两点集凸包的最短距离，返回 (平方距离, 左右见证点, 左右支撑行号)。

<a id="sindre_cgal-geometry_weights"></a>

## sindre_cgal.geometry_weights

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/geometry_weights.py)

- `get_local_weights(points, *, method='cotangent')` 批量计算原始局部权重，输入行序为 [p0, p1, p2, query]。
- `get_triangle_region_areas(triangles, *, method='barycentric')` 批量计算三角形贡献；重心与混合 Voronoi 面积归属于中间顶点。

<a id="sindre_cgal-halfedge_face_join"></a>

## sindre_cgal.halfedge_face_join

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/halfedge_face_join.py)

- 类 `CoplanarFaceJoinResult` 合并后的面数组、输出面对应的原始行号及合并来源。
- `join_coplanar_faces(vertices, face_offsets, face_vertices, edge)` 删除选定内边，将两侧的简单共面多边形并为一面，不三角化。

<a id="sindre_cgal-halfspace_projection"></a>

## sindre_cgal.halfspace_projection

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/halfspace_projection.py)

- `project_points_to_halfspaces(points, normals, offsets)` 把每个查询点正交投影到二维或三维闭凸区域。

<a id="sindre_cgal-hexahedral_complex"></a>

## sindre_cgal.hexahedral_complex

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/hexahedral_complex.py)

- `get_hexahedral_incidence(vertices, cells)` 拼合已有六面体，返回 (facets, cell_facets, signs, facet_cells, boundary)。

<a id="sindre_cgal-high_dimensional_geometry"></a>

## sindre_cgal.high_dimensional_geometry

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/high_dimensional_geometry.py)

- `get_delaunay_triangulation(points)` 返回 4 至 8 维点集的 (cells, neighbors, hull, representatives)。

<a id="sindre_cgal-hyperbolic_surface"></a>

## sindre_cgal.hyperbolic_surface

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/hyperbolic_surface.py)

- 类 `Genus2HyperbolicTriangulation` 六个局部图幅和九条成对粘合边，商空间中恰有一个顶点。
- `generate_genus2_hyperbolic_domain(seed)` 从 CGAL 的固定 seed 工厂取得四个逆时针顶点，负坐标补余四个。
- `triangulate_genus2_hyperbolic_domain(vertices)` 精确剖分基本域 (p0,p1,p2,p3,-p0,-p1,-p2,-p3)，仅支持对边粘合。

<a id="sindre_cgal-hyperbolic_triangulation"></a>

## sindre_cgal.hyperbolic_triangulation

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/hyperbolic_triangulation.py)

- `get_hyperbolic_delaunay(points)` 返回 (faces, edges, representatives)，均为 int32 原始点索引。

<a id="sindre_cgal-interpolation"></a>

## sindre_cgal.interpolation

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/interpolation.py)

- 类 `NaturalNeighborInterpolator2D` 从 (N,2) 非共线、互不重复的有限点建立可复用的插值器。
  - `__init__(self, sites)`
  - `get_weights(self, queries)` 返回 (offsets, indices, weights)，按查询存储压缩行权重。
  - `interpolate(self, queries, values)` 插值 (N,) 标量或 (N,K) 多通道值，凸包外结果为 NaN。
- `get_polygon_barycentric_coordinates(polygon, queries, *, method='mean_value')` 返回 (Q,N) 广义重心权重，一列对应一个原多边形顶点。

<a id="sindre_cgal-intersections"></a>

## sindre_cgal.intersections

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/intersections.py)

- `intersection_mesh_mesh(A: VerticesFaces, B: VerticesFaces) -> PolylinesNumpy` Compute the intersection of tow meshes.

<a id="sindre_cgal-interval_index"></a>

## sindre_cgal.interval_index

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/interval_index.py)

- 类 `IntervalIndex` 构造 CGAL 区间跳表，使用 float64 端点与原始区间行号。
  - `__init__(self, intervals, *, closed=(True, True))`
  - `insert(self, intervals, *, closed=(True, True))` 插入区间批次，返回每一行的新 int32 编号；编号递增且不复用。
  - `remove(self, ids)` 删除一维整数编号数组中的区间；不存在、已删除或重复编号均拒绝。
  - `get_containing(self, points)` 返回 (offsets, interval_ids)，均为 int32 一维数组。

<a id="sindre_cgal-intrinsic_geodesics"></a>

## sindre_cgal.intrinsic_geodesics

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/intrinsic_geodesics.py)

- `get_intrinsic_heat_geodesic_distances(mesh, sources)` 以 CGAL 内蕴 Delaunay 热法逐源求距离，再取逐顶点最小值。

<a id="sindre_cgal-isolation"></a>

## sindre_cgal.isolation

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/isolation.py)

- 类 `WorkerCrashedError` 工作进程提前退出；该任务未重试。
  - `__init__(self, algorithm, pid, exitcode)`
- 类 `AlgorithmTimeoutError` 本次任务超时；出问题的工作进程已被结束。
- 类 `RemoteAlgorithmError` 工作进程报告的 Python 错误；原错误类型与调用栈保留为文本。
  - `__init__(self, algorithm, remote_type, remote_traceback)`
- 类 `IsolatedAlgorithmPool` 复用独立工作进程；每个进程一次只处理一项，崩溃或超时不影响其他通道。
  - `__init__(self, max_workers=2, *, timeout=120.0)`
  - `submit(self, algorithm, /, *args, **kwargs)` 提交 module:function；参数和返回值可直接使用普通 NumPy 数组。
  - `run(self, algorithm, /, *args, **kwargs)` 同步执行；适合单项调用，批量并行使用 submit。
  - `shutdown(self, wait=True, *, cancel_futures=False)` 关闭池；wait=False 时仍会在已领取任务结束后回收进程。

<a id="sindre_cgal-isolines"></a>

## sindre_cgal.isolines

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/isolines.py)

- `isolines(mesh: Mesh, scalars: Union[str, Sequence[float]], isovalues: Optional[List[float]]=None, n: Optional[int]=None, resample: Union[int, bool]=True, smoothing: int=0) -> PolylinesNumpy` Extract isoline polylines from vertex scalar field.

<a id="sindre_cgal-isosurfacing"></a>

## sindre_cgal.isosurfacing

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/isosurfacing.py)

- `get_grid_isosurface(values, level=0.0, *, origin=(0, 0, 0), spacing=(1, 1, 1), method='topological_marching_cubes', quads=False)` 返回 (vertices, faces)：标量 values[i,j,k] 位于 origin+spacing*(i,j,k)。

<a id="sindre_cgal-kernel_d_predicates"></a>

## sindre_cgal.kernel_d_predicates

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/kernel_d_predicates.py)

- `get_affine_rank(points)` 返回 (...,N,D) 点批各自的仿射维数；空点集为 -1，单点为 0。
- `get_simplex_orientation(simplices)` 返回 (...,D+1,D) 单纯形方向：-1、0、+1，0 表示仿射退化。
- `is_in_simplex(simplices, queries)` 检测每个查询是否落在对应闭单纯形内，含边界。
- `get_circumsphere_side(simplices, queries)` 对满维非退化单纯形的外接球分类：外部 -1、球面 0、内部 +1。
- `compare_squared_distances(centers, left, right)` 比较对应中心到左点、右点的平方距离，返回 -1、0、+1。

<a id="sindre_cgal-labeled_volume_meshing"></a>

## sindre_cgal.labeled_volume_meshing

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/labeled_volume_meshing.py)

- `generate_labeled_volume_mesh(fields, *, cell_size, material_ids=None, origin=(0.0, 0.0, 0.0), spacing=(1.0, 1.0, 1.0), facet_size=None, facet_distance=None, facet_angle=25.0, cell_radius_edge_ratio=3.0, max_vertices=100000, seed=0)` 从规则网格的有界材料场生成原生 CGAL Mesh_3 四面体。

<a id="sindre_cgal-lattice_volumes"></a>

## sindre_cgal.lattice_volumes

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/lattice_volumes.py)

- `get_lattice_simplex_volumes(simplices)` 输入 (...,3,2) 三角形或 (...,4,3) 四面体，返回 Python 整数数组。

<a id="sindre_cgal-material_interfaces"></a>

## sindre_cgal.material_interfaces

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/material_interfaces.py)

- `get_material_interfaces(vertices, cells, materials, material=None)` 提取已有体网格的界面，不重网格化：返回 (faces, face_cells, face_materials, junction_edges)。

<a id="sindre_cgal-measure"></a>

## sindre_cgal.measure

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/measure.py)

- `mesh_area(mesh: VerticesFaces) -> float` Compute the area of a triangle mesh.
- `mesh_volume(mesh: VerticesFaces) -> float` Compute the volume of a closed triangle mesh.
- `mesh_centroid(mesh: VerticesFaces) -> list[float]` Compute the centroid of a the volume of a closed triangle mesh.
- `get_face_areas(mesh: VerticesFaces) -> np.ndarray` 按原面顺序返回逐面面积。
- `get_mesh_normals(mesh: VerticesFaces) -> tuple[np.ndarray, np.ndarray]` 返回面和顶点法线，分别保持输入顺序。
- `get_sharp_edges(mesh: VerticesFaces, angle: float, *, include_boundary: bool=False) -> np.ndarray` 按二面折角（度）提取锐边，返回原顶点索引对。
- `get_face_component_ids(mesh: VerticesFaces) -> np.ndarray` 返回逐面的连通分量编号，只有共享边才算相连。

<a id="sindre_cgal-mesh_angle_smoothing"></a>

## sindre_cgal.mesh_angle_smoothing

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/mesh_angle_smoothing.py)

- `smooth_mesh_angles(mesh, *, iterations=10, fixed_vertices=(), constrained_edges=(), project=True)` 执行原生 CGAL 角度平滑，返回 (vertices, faces)，不改变输入。

<a id="sindre_cgal-mesh_clipping"></a>

## sindre_cgal.mesh_clipping

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/mesh_clipping.py)

- `clip_mesh_plane(mesh, plane, *, keep='negative', cap=False)` 裁剪三角网格到 ax+by+cz+d 的指定一侧，返回 (vertices, faces)。

<a id="sindre_cgal-mesh_hole_filling"></a>

## sindre_cgal.mesh_hole_filling

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/mesh_hole_filling.py)

- 类 `HoleFillResult` 补孔后的网格及追加的面、顶点行号。
- `get_mesh_boundary_loops(mesh)` 返回有向流形三角网格的边界环，每个环为原始 int32 顶点行号。
- `fill_mesh_hole(mesh, boundary, *, refine=False, density=math.sqrt(2.0), prefer_planar=True, allow_cubic=False)` 以 CGAL 原生方法补一个完整边界环，返回新网格和补片行号。
- `triangulate_hole_polyline(points, *, prefer_planar=True, allow_cubic=False)` 从单条有序三维边界生成只引用原输入点的 int32 补片面；无需原网格，不增加顶点。

<a id="sindre_cgal-mesh_seams"></a>

## sindre_cgal.mesh_seams

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/mesh_seams.py)

- `cut_mesh_seams(mesh, seam_edges)` 返回 (vertices, faces, source_vertex, seam_sides)。

<a id="sindre_cgal-meshing"></a>

## sindre_cgal.meshing

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/meshing.py)

- `trimesh_remesh(mesh: VerticesFaces, target_edge_length: float | None=None, number_of_iterations: int=10, do_project: bool=True, protect_boundary: bool=False, protect_sharp_edges_angle_deg: float=0.0, keep_points=None, *, adaptive=False, min_edge_length=None, max_edge_length=None, tolerance=None) -> VerticesFacesNumpy` 原生均匀/曲率自适应重网格；自适应模式不传 target_edge_length，提供三个尺寸场参数。冻结边过长时明确拒绝；尺寸场容差不是最终形态误差保证。均匀模式目标边长为 0 时禁拆边/塌边但保留其他操作；负值不支持，零尺寸仍拒绝过长冻结边。迭代次数均匀 0～1000、自适应 1～1000，锐边角度 0～180°。
- `trimesh_dual(mesh: VerticesFaces, length_factor: float=1.0, number_of_iterations: int=10, angle_radians: float=0.9, scale_factor: float=1.0, fixed_vertices: list[int]=[]) -> tuple[np.ndarray, list[list[int]]]` Create a dual mesh from a triangular mesh with variable-length faces.

<a id="sindre_cgal-parameterization"></a>

## sindre_cgal.parameterization

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/parameterization.py)

- `parameterize_disk(mesh, *, method='mean_value')` 返回原顶点顺序的 Nx2 UV，支持已切开的单个拓扑圆盘。

<a id="sindre_cgal-periodic_regular"></a>

## sindre_cgal.periodic_regular

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/periodic_regular.py)

- `get_periodic_regular_triangulation(points, weights, *, period=1.0, origin=None)` 返回 (tetrahedra, offsets, representative_rows, hidden) 的 NumPy 数组。

<a id="sindre_cgal-periodic_volume_meshing"></a>

## sindre_cgal.periodic_volume_meshing

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/periodic_volume_meshing.py)

- `generate_periodic_volume_mesh(values, *, level=0.0, cell_size, facet_size=None, facet_distance=None, facet_angle=25.0, cell_radius_edge_ratio=3.0, mesh_both=True, max_vertices=100000, seed=0)` 在单位周期立方体 [0,1)^3 内生成原生 CGAL 周期四面体网格。

<a id="sindre_cgal-planar_edge_flip"></a>

## sindre_cgal.planar_edge_flip

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/planar_edge_flip.py)

- 类 `PlanarEdgeFlipResult` 翻转后的面、对边邻面、变更行号和新对角线。
- `flip_planar_triangulation_edge(vertices, faces, edge)` 只翻转既有二维三角剖分的一条内边，不重新三角化或移动顶点。

<a id="sindre_cgal-planar_mold_casting"></a>

## sindre_cgal.planar_mold_casting

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/planar_mold_casting.py)

- `get_mold_pullout_edges(polygon, directions)` 返回每个平移方向的脱模出口边原始编号，不能脱模时为 -1。
- `get_mold_pullout_ranges(polygon)` 返回 (top_edges, boundary_directions, boundary_refs)。

<a id="sindre_cgal-planar_nef"></a>

## sindre_cgal.planar_nef

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/planar_nef.py)

- 类 `PlanarNefSet` 可组合的精确平面集合，仅对外提供数组构造及批量成员查询。
  - `__init__(self, native)`
  - `from_polygon(cls, vertices, *, closed=True)` 从简单无洞多边形构造，允许任意绕序与首尾重复。
  - `from_halfplane(cls, coefficients, *, closed=True)` a*x+b*y+c >= 0 或 > 0 一侧的无界集合。
  - `contains(self, points)` 按集合而非其闭包判断，返回逐行布尔值。
  - `interior(self)` 返回相对于二维平面的内部。
  - `closure(self)` 返回闭包。
  - `boundary(self)` 返回拓扑边界本身，可保留比面更低维的集合。

<a id="sindre_cgal-planar_optimization"></a>

## sindre_cgal.planar_optimization

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/planar_optimization.py)

- `get_maximum_inscribed_polygon(points, k, *, objective='area')` 返回凸包上面积或周长最大的 k 边形，有序输出原始点行号。
- `get_largest_empty_rectangle(points, bounds)` 返回给定轴对齐区域内最大的轴对齐空矩形，点可落在边界上。

<a id="sindre_cgal-planar_point_set"></a>

## sindre_cgal.planar_point_set

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/planar_point_set.py)

- 类 `PlanarPointSet` 管理二维点并重复查询闭三角形与轴对齐矩形。
  - `__init__(self, points)`
  - `insert(self, points)` 插入 (M,2) 坐标，返回 M 个新分配的 int32 行号。
  - `remove(self, ids)` 删除一维整数编号数组；重复、未知或已删除的编号均拒绝。
  - `get_points_in_triangle(self, corners)` 返回 (3,2) 非退化三角形内的排序 int32 行号，包含边界，允许任一绕序。
  - `get_points_in_box(self, lower, upper)` 返回正面积轴对齐矩形内的排序 int32 行号，包含边界。

<a id="sindre_cgal-planar_polygons"></a>

## sindre_cgal.planar_polygons

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/planar_polygons.py)

- `repair_polygon(ring, *, rule='even_odd')` 修复自交二维轮廓，返回 [[外环, 孔, ...], ...]，不重复首点。
- `polygon_boolean(left, right, *, operation)` 计算两个多面域的并、交、差或异或。
- `minkowski_sum(left, right)` 计算两个二维面域的 Minkowski 和，各输入为 [外环, 孔, ...]。
- `is_y_monotone_polygon(ring)` 判断简单无孔二维环是否 y 单调，不生成分区。
- `partition_polygon(ring, *, method='convex')` 把无孔简单环分成凸片或 y 单调片，返回各片的原始顶点行号。
- `get_visibility_polygon(polygon, query)` 返回查询点在带孔面域中的正则可见域，输出逆时针 Nx2 外环。

<a id="sindre_cgal-planar_segments"></a>

## sindre_cgal.planar_segments

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/planar_segments.py)

- `has_segment_intersections(segments, *, include_shared_endpoints=False)` 用扫描线判定任意一对线段相交；默认不计两端点恰好相接。
- `get_segment_intersection_points(segments, *, include_endpoints=False)` 返回 N×2 精确扫描得到的事件点；默认省略仅共享端点。
- `split_segments_at_intersections(segments, *, keep_overlaps=False)` 在交点及重叠边界处切分，返回 N×2×2 线段，无来源索引。
- `snap_round_segments(segments, pixel_size, *, iterated=True)` 将每条线段变为穿过像素中心的折线，列表顺序与输入线段一致。

<a id="sindre_cgal-point_distance_bounds"></a>

## sindre_cgal.point_distance_bounds

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/point_distance_bounds.py)

- `get_point_distance_bounds(left, right)` 返回逐点欧氏距离的最窄 float64 闭区间 [..., 2]，与坐标同单位。
- `compare_point_distances(left, right, radius)` 精确比较逐点欧氏距离与有限非负半径，返回 int8 的 -1、0、+1。

<a id="sindre_cgal-point_geometry"></a>

## sindre_cgal.point_geometry

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/point_geometry.py)

- `convex_hull_indices(points)` 返回点集凸包，不复制顶点，支持二维和三维坐标。
- `tetrahedralize_points(points, *, weights=None)` 返回原始点索引构成的正向四面体，仅用于无边界约束的点集。
- `get_spherical_delaunay(points, *, center=(0, 0, 0), radius=1.0)` 将三维输入沿径向投到指定球面，返回 (投影点, 实面, 补拓扑面)。
- `get_periodic_delaunay(points, *, period=1.0, origin=None)` 正方形或立方体周期域上的 Delaunay，返回 (原行号, 每角整数偏移)。

<a id="sindre_cgal-point_orthtree"></a>

## sindre_cgal.point_orthtree

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/point_orthtree.py)

- `partition_points(points, *, max_depth=10, max_points=20)` 按格子容量构建四叉树/八叉树，返回 (bounds, parent, children, point_leaf)。

<a id="sindre_cgal-pointset_scales"></a>

## sindre_cgal.pointset_scales

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/pointset_scales.py)

- `get_average_point_spacing(points, neighbors=6)` 返回 CGAL 的全局平均欧氏邻距，单位与坐标相同。
- `get_local_point_scales(points, queries=None)` 返回查询位置的 (估计邻居数, 局部半径) 原生 CGAL 数组。

<a id="sindre_cgal-polygon_gluings"></a>

## sindre_cgal.polygon_gluings

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/polygon_gluings.py)

- 类 `GluedPolygonTopology` 侧边和整体拓扑；所有索引/计数为 int32。
- `analyze_polygon_edge_gluings(side_counts, pairings=None)` 按需反向粘接抽象多边形的侧边，返回商曲面拓扑。

<a id="sindre_cgal-polygon_mesh_connectivity"></a>

## sindre_cgal.polygon_mesh_connectivity

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/polygon_mesh_connectivity.py)

- 类 `PolygonMeshConnectivity` 整型半边表、输入面环对照、顶点出边扇区。
- `get_polygon_mesh_connectivity(vertices, face_offsets, face_vertices)` 查询三角面与任意多边形面混合网格的半边、面环、顶点扇区。

<a id="sindre_cgal-polygon_queries"></a>

## sindre_cgal.polygon_queries

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/polygon_queries.py)

- 类 `PolygonProperties` 二维闭环简单性、凸性、有向面积与方向。
- `get_polygon_properties(ring)` 返回无孔二维闭环属性；内部使用 CGAL 精确算术。
- `classify_points_in_polygon(ring, queries)` 对简单无孔闭环批量分类；原查询行序返回内 +1、边界 0、外 -1。

<a id="sindre_cgal-polyhedral_facet_split"></a>

## sindre_cgal.polyhedral_facet_split

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/polyhedral_facet_split.py)

- `split_polyhedral_facet(vertices, face_offsets, face_vertices, facet_id, endpoint_a, endpoint_b)` 返回新面的 CSR 偏移、角点索引和各面的原始行号。

<a id="sindre_cgal-polylines"></a>

## sindre_cgal.polylines

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/polylines.py)

- `simplify_polylines(polylines: List[PointsList], threshold: float) -> List[NDArray]` Simplify multiple polylines using Douglas-Peucker algorithm.
- `simplify_polyline(polyline: PointsList, threshold: float) -> NDArray` Simplify a single polyline using Douglas-Peucker algorithm.
- `closest_points_on_polyline(query_points: PointsList, polyline: PointsList) -> NDArray` Find closest points on a polyline for a batch of query points.
- `simplify_planar_polylines(polylines, tolerance, *, closed=False)` 联合简化 (Ni,2) 折线，保留端点、交会和不同折线的拓扑。
- `is_frechet_distance_larger(left, right, threshold)` 判定两条二维或三维有序折线的连续 Fréchet 距离是否大于给定阈值。
- `get_frechet_distance_interval(left, right, *, error)` 返回包含连续 Fréchet 距离的 [下界, 上界]，宽度不超过 error。

<a id="sindre_cgal-polynomial_algorithms"></a>

## sindre_cgal.polynomial_algorithms

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/polynomial_algorithms.py)

- `get_polynomial_gcd(left, right)` 返回两个一元多项式的首一最大公因子；系数由常数项起排列。
- `square_free_decompose(coefficients)` 返回 (leading, factors, multiplicities)，满足 leading * ∏ factors[i]**multiplicities[i]。

<a id="sindre_cgal-projection"></a>

## sindre_cgal.projection

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/projection.py)

- `project_mesh_on_mesh(mesh_source: VerticesFaces, mesh_target: VerticesFaces) -> VerticesFaces` Project mesh_source vertices onto mesh_target surface.
- `pull_mesh_on_mesh(mesh_source: VerticesFaces, mesh_target: VerticesFaces) -> VerticesFaces` Pull mesh_source vertices onto mesh_target surface using mesh_source normals.
- `project_points_on_mesh(points: list[list[float]], mesh: VerticesFaces) -> list[list[float]]` Project points onto a mesh by closest perpendicular distance.
- `pull_points_on_mesh(points: list[list[float]], normals: list[list[float]], mesh: VerticesFaces) -> list[list[float]]` Pull points onto a mesh surface using ray-mesh intersection along normal vectors.

<a id="sindre_cgal-reconstruction"></a>

## sindre_cgal.reconstruction

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/reconstruction.py)

- `advancing_front_surface_reconstruction(points, *, radius_ratio_bound=5.0, beta=0.52)` 从无须法线的点集重建三角曲面，返回 (M,3) 原始顶点行索引。
- `scale_space_surface_reconstruction(points, *, iterations=2, smoothing_radius=None, max_edge_length=0.0, radius_ratio_bound=5.0, beta=0.52, mesher='advancing_front', alpha_radius=None, force_manifold=False)` 对带噪点云进行尺度空间重建，返回平滑后的 (N,3) 坐标与 (M,3) 面索引。
- `poisson_surface_reconstruction(points: Union[list[Point], FloatNx3], normals: Union[list[Vector], FloatNx3], sm_angle: float=20.0, sm_radius: float=30.0, sm_distance: float=0.375) -> Tuple[FloatNx3, IntNx3]` Reconstruct a surface from a point cloud using the Poisson surface reconstruction algorithm.
- `pointset_outlier_removal(points: Union[list[Point], FloatNx3], nnnbrs: int=10, radius: float=1.0) -> FloatNx3` Remove outliers from a point cloud using the point set outlier removal algorithm.
- `pointset_reduction(points: Union[list[Point], FloatNx3], spacing: float=2) -> FloatNx3` Reduce a point cloud with CGAL grid simplification.
- `get_pointset_hierarchy_indices(points, *, cluster_size=10, maximum_variation=1.0 / 3.0)` 按局部密度和表面变化自适应降采样，返回递增的原始 int32 行号。
- `pointset_wlop_regularization(points, *, retain_percentage=20.0, neighbor_radius=None, iterations=35, require_uniform_sampling=False)` 按 WLOP 对无向点云降采样并去噪，返回新的 (M,3) float64 坐标。
- `pointset_bilateral_smoothing(points, normals, *, neighbors=12, neighbor_radius=None, sharpness_angle=30.0, iterations=1)` 按局部法线方向做双边去噪，返回同顺序的 (points, normals) 两个 (N,3) 数组。
- `pointset_edge_aware_upsampling(points, normals, *, target_count, neighbor_radius=None, sharpness_angle=30.0, edge_sensitivity=1.0)` 利用已定向法线做保边上采样，返回 (points, normals) 两个 (target_count,3) 数组。
- `pointset_smoothing(points: Union[list[Point], FloatNx3], neighbors: int=8, iterations: int=1) -> FloatNx3` Remove outliers from a point cloud using the point set outlier removal algorithm.
- `pointset_normal_estimation(points: Union[list[Point], FloatNx3], neighbors: int=8, erase: bool=False, *, method='pca', offset_radius=None, convolution_radius=None) -> Tuple[FloatNx3, FloatNx3]` 估计点云法线并用最小生成树统一方向。

<a id="sindre_cgal-repair"></a>

## sindre_cgal.repair

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/repair.py)

- `get_self_intersections(vertices, faces)` 返回 (K, 2) 原始面索引，退化面按 CGAL 约定为 (i,i)。
- `has_self_intersections(vertices, faces)` 判断三角面集合是否存在自相交或退化面。
- `autorefine(vertices, faces, *, iterations=5, grid_size=23)` 精确切分并迭代舍入；失败抛异常，不保证输出水密或流形。
- `alpha_wrap(vertices, faces, *, alpha, offset)` 重建无自相交水密外壳，允许改变原始拓扑、边界及表面位置。
- `alpha_wrap_points(points, *, alpha, offset)` 包裹非空 (N, 3) 点集，返回无自相交的水密三角网格。
- `clean_triangle_soup(vertices, faces, *, require_same_orientation=True)` 合并坐标完全一致的顶点，移除退化面、重复面及孤立点。
- `orient_triangle_soup(vertices, faces)` 返回绕序一致的面索引，不改顶点或输入数组。
- `has_volume_boundary(vertices, faces)` 按 CGAL 判断现有绕序是否围成有界或无界体域，不修改网格。输入必须为非空、封闭、无退化、自相交、孤立点或非流形的三角网格，否则抛出 `ValueError`；合法输入的壳体绕序不兼容则返回 `False`。

<a id="sindre_cgal-rounded_offsets_2"></a>

## sindre_cgal.rounded_offsets_2

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/rounded_offsets_2.py)

- 类 `RoundedOffsetLoop` 环由统一的有向边数据表示。
- `approximated_disk_offset(polygon, radius, *, error_bound)` 用 CGAL 有误差界的圆盘偏移扩大 [外环, 孔, ...]，保留圆弧。
- `approximated_disk_inset(ring, radius, *, error_bound)` 用 CGAL 有误差界的圆盘内缩缩小无孔简单环；格式同圆盘偏移。

<a id="sindre_cgal-segment_arrangement"></a>

## sindre_cgal.segment_arrangement

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/segment_arrangement.py)

- 类 `SegmentArrangementGeometry` 排列图的坐标和整型连接表。
- 类 `SegmentArrangement2` 从 (N,2,2) 线段建立原生 CGAL 二维排列。
  - `__init__(self, segments)`
  - `get_geometry(self)` 返回顶点、全半边、面数量、边界环和源线段 CSR。
  - `locate(self, xy)` 返回 (locations, offsets, source_ids)，形状分别 (N,2)、(N+1,)、一维。

<a id="sindre_cgal-segment_delaunay"></a>

## sindre_cgal.segment_delaunay

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/segment_delaunay.py)

- 类 `SegmentDelaunayGraph2` 构建可重复查询的点/线段图，输入点 (N,2)、线段 (M,2,2)。
  - `__init__(self, points=None, segments=None, *, metric='euclidean')`
  - `get_sites(self)` 返回 (sites, offsets, sources)，按站点行号对齐的坐标和压缩来源索引。
  - `get_edges(self)` 返回图站点间 (E,2) 的排序去重邻接，不返回对偶边曲线或长度。
  - `get_nearest(self, queries)` 返回各查询点的最近图站点行号；等距由 CGAL 选择，空图返回 -1。

<a id="sindre_cgal-segment_envelope"></a>

## sindre_cgal.segment_envelope

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/segment_envelope.py)

- `get_segment_envelope(segments, *, side='lower')` 返回 (intervals, events, interval_offsets, interval_ids, event_offsets, event_ids)。

<a id="sindre_cgal-segmentation"></a>

## sindre_cgal.segmentation

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/segmentation.py)

- `get_shape_diameter(mesh, *, rays=25, cone_angle=120.0, normalized=True)` 返回朝外封闭曲面的逐面形状直径，用输入面的原始顺序。
- `segment_mesh(mesh, *, scores=None, clusters=None, smoothing=0.26)` 按形状直径切分曲面，返回逐面分区标签及实际分区数量。

<a id="sindre_cgal-shape_detection"></a>

## sindre_cgal.shape_detection

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/shape_detection.py)

- `detect_pointset_planes(points, normals, *, max_distance, neighbors=12, max_angle=20.0, min_region_size=10)` 以 CGAL 近邻区域增长找平面，返回 (labels, planes)。
- `detect_mesh_planes((vertices, faces), *, max_distance, max_angle=25.0, min_region_size=1)` 依三角面共边关系生长平面。返回原面序标签（未分配为 `-1`）和归一化的 `(a,b,c,d)` 平面；不要求闭合，不修改输入，也不自动修复退化面。

<a id="sindre_cgal-shape_ransac"></a>

## sindre_cgal.shape_ransac

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/shape_ransac.py)

- 类 `PlaneModel` 单位法向和平面常数；方程为 normal · x + offset = 0。
- 类 `SphereModel` 球心与半径，使用原坐标单位。
- 类 `CylinderModel` 圆柱轴上的一点、单位方向和半径；轴的正负方向等价。
- 类 `ConeModel` 锥顶、从锥顶指向锥体的轴向、轴线至锥面半角（弧度）。
- 类 `TorusModel` 环心、单位对称轴、主半径和管半径。
- `detect_pointset_shapes_ransac(points, normals, *, epsilon, cluster_epsilon, min_points=10, normal_angle=25.0, probability=0.05, models=('plane', 'sphere', 'cylinder', 'cone', 'torus'), seed=0)` 返回 (labels, models)，标签按原始点行序排列，-1 表示未分配。

<a id="sindre_cgal-shape_regularization"></a>

## sindre_cgal.shape_regularization

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/shape_regularization.py)

- `regularize_planes(points, planes, labels, *, parallel=True, orthogonal=False, coplanar=True, symmetry_axis=None, max_angle=10.0, max_offset=0.01)` 正规化已拟合的三维平面关系，返回同顺序 (M,4) 系数。
- `regularize_contour_2d(contour, *, max_offset, closed=True, method='multiple', max_angle=10.0, min_edge_length=0.0)` 正规化二维有序轮廓的近似平行、正交与共线关系，返回 (K,2) 浮点坐标。

<a id="sindre_cgal-simplex_sampling"></a>

## sindre_cgal.simplex_sampling

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/simplex_sampling.py)

- `sample_triangle_mesh(vertices, faces, count, *, seed=0)` 按面积在二维三角形或三维三角面上均匀、有放回地采样。
- `sample_tetrahedral_mesh(vertices, tetrahedra, count, *, seed=0)` 按绝对体积在四面体内均匀、有放回地采样。

<a id="sindre_cgal-simplification"></a>

## sindre_cgal.simplification

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/simplification.py)

- `simplify_mesh(mesh, edge_ratio=None, *, target_face_count=None, preserve_boundary=True, feature_edges=None)` 按保留边数比例或正整数目标面数减面（两者选一），返回新的 (vertices, faces)。目标面数是 `<=` 的停止条件，不同于 CGAL 原生谓词的严格 `<`；单次折叠可能低于目标，约束也可能使目标不可达。

<a id="sindre_cgal-skeletonization"></a>

## sindre_cgal.skeletonization

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/skeletonization.py)

- `get_mesh_skeleton_graph(mesh: VerticesFaces) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]` 返回骨架点 (K,3)、索引边 (L,2) 和逐骨架点的原顶点索引。
- `mesh_skeleton(mesh: VerticesFaces) -> PolylinesNumpySkeleton` 以原有的端点坐标列表返回曲线骨架的边。
- `mesh_skeleton_with_mapping(mesh: VerticesFaces) -> tuple[PolylinesNumpySkeleton, SkeletonVertexMapping]` 以原有格式返回各骨架边的端点坐标及对应原顶点索引。

<a id="sindre_cgal-skin_surface"></a>

## sindre_cgal.skin_surface

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/skin_surface.py)

- `generate_skin_surface(centers, weights, *, shrink_factor=0.5, grow_balls=True, subdivisions=0, max_faces=300000)` 从 (N,3) 球心及 N 个正平方半径生成 Skin Surface。

<a id="sindre_cgal-slicer"></a>

## sindre_cgal.slicer

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/slicer.py)

- `slice_mesh_planes(mesh: VerticesFaces, planes: list[Plane]) -> PolylinesNumpy` Slice a mesh by a list of planes.

<a id="sindre_cgal-solid_minkowski"></a>

## sindre_cgal.solid_minkowski

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/solid_minkowski.py)

- `get_minkowski_sum(left, right)` 接受两个一致朝外的闭合三角壳，返回和体的顶点/三角面数组。

<a id="sindre_cgal-sorted_pair_sums"></a>

## sindre_cgal.sorted_pair_sums

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/sorted_pair_sums.py)

- `get_pair_sum_lower_bound(left, right, threshold)` 返回不小于阈值的最小 a[i]+b[j] 及原始索引 (sum, i, j)。

<a id="sindre_cgal-spanners"></a>

## sindre_cgal.spanners

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/spanners.py)

- `get_cone_graph(points, *, method='theta', cones=6, direction=(1, 0), selection='all')` 返回 (原始点行号的无向边 Mx2, 欧氏边长 M)。

<a id="sindre_cgal-spatial"></a>

## sindre_cgal.spatial

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/spatial.py)

- 类 `TriangleAABBTree` 复制三角形数据并建立 AABB 树，可重复查询，允许开口网格。
  - `__init__(self, vertices, faces)`
  - `get_closest_points(self, points)` 返回最近点 (N,3)、面号 (N,) 和平方距离 (N,)；等距时不保证选中哪一面。
  - `get_segment_intersections(self, start, end)` 返回逐线段的相交面号列表，包含接触，不返回交点或内部判定。
- 类 `PointKDTree` 索引三维离散样本，支持多次查询，重复坐标保留各自的原点号。
  - `__init__(self, points)`
  - `get_neighbors(self, points, k, *, farthest=False)` 批量返回邻居索引和平方距离；并列时按原点号排序。
  - `get_points_in_radius(self, center, radius)` 返回闭球内的原点索引，按原输入顺序排列。
  - `get_points_in_box(self, lower, upper)` 返回闭合轴对齐盒内的原点索引，按原输入顺序排列。
- 类 `ClosedMeshClassifier` 可复用的封闭三角网格点分类器；按壳层奇偶规则判定。
  - `__init__(self, vertices, faces)`
  - `classify(self, points)` 按输入点顺序返回标签：1 内部、0 边界、-1 外部。
- `get_mesh_hausdorff_distance(mesh_a, mesh_b, *, error_bound, symmetric=True)` 在指定绝对误差界内估计三角面之间的 Hausdorff 距离。
- `is_mesh_hausdorff_distance_larger(mesh_a, mesh_b, *, distance_bound, error_bound, symmetric=True)` 原生判定是否超过距离阈值，可提前返回。两个界限均使用坐标单位；靠近阈值时结果受误差界影响。

<a id="sindre_cgal-spatial_nef"></a>

## sindre_cgal.spatial_nef

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/spatial_nef.py)

- 类 `SpatialNefSet` 原生三维 Nef 集合。按输入 float64 的精确二进制有理值计算。
  - `__init__(self, native)`
  - `empty(cls)` 构造空集。
  - `complete(cls)` 构造全集。
  - `from_halfspace(cls, coefficients, *, closed=True)` 构造 a*x+b*y+c*z+d >= 0（或 > 0）的无界半空间。
  - `locate(self, points)` 返回 (included, dimension)，逐行标记成员及所在 SNC 分划的 0–3 维。
  - `contains(self, points)` 按实际集合（而非闭包）判断，返回逐点布尔值。
  - `interior(self)` 返回相对于三维环境的内部。
  - `closure(self)` 返回集合的闭包。
  - `boundary(self)` 返回集合的拓扑边界。
  - `regularization(self)` 返回内部的闭包；明确移除独立低维片。

<a id="sindre_cgal-spatial_sorting"></a>

## sindre_cgal.spatial_sorting

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/spatial_sorting.py)

- `get_spatial_sort_order(points, *, method='hilbert', pivot='median')` 返回原始点的行号排列；不改变坐标，重复行、退化轴均可保留。

<a id="sindre_cgal-spherical_intersections"></a>

## sindre_cgal.spherical_intersections

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/spherical_intersections.py)

- `intersect_spheres(first, second)` 返回 (points, circles, coincident)，球面为 (cx,cy,cz,r)，r>0。
- `intersect_plane_sphere(plane, sphere)` 返回 (points, circles)，结果格式与两球面相同但没有重合状态。
- `intersect_line_sphere(line, sphere, *, segment=False)` 返回 (points, multiplicities)，相切点重数为 2。
- `intersect_circle_sphere(circle, sphere)` 返回 (points, multiplicities, contained)，整圆在球面上时 contained=True。

<a id="sindre_cgal-straight_skeleton_2"></a>

## sindre_cgal.straight_skeleton_2

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/straight_skeleton_2.py)

- `graph_from_skeleton_data(points: VerticesNumpy, indices: IntNx1, edges: IntNx2, edge_types: IntNx1) -> Graph` Create a graph from the skeleton data.
- `interior_straight_skeleton(points, as_graph=True) -> Union[Graph, Tuple[VerticesNumpy, IntNx1, IntNx2, IntNx1]]` Compute the skeleton of a 2D polygon.
- `interior_straight_skeleton_with_holes(points, holes, as_graph=True) -> Union[Graph, Tuple[VerticesNumpy, IntNx1, IntNx2, IntNx1]]` Compute the skeleton of a 2D polygon with holes.
- `offset_polygon(points, offset) -> list[Polygon]` Compute the offset from a 2D polygon.
- `offset_polygon_with_holes(points, holes, offset) -> list[Tuple[Polygon, list[Polygon]]]` Compute the offset from a 2D polygon with holes.
- `weighted_offset_polygon(points, offset, weights) -> list[Polygon]` Compute the offset from a 2D polygon with weights.
- `extrude(points, holes=None, weights=None, angles=None, maximum_height=None) -> Tuple[Mesh, List[Line]]` Extrude a 2D polygon into a closed 3D roof mesh using the straight skeleton.

<a id="sindre_cgal-streamlines"></a>

## sindre_cgal.streamlines

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/streamlines.py)

- 类 `StreamlineStop` 沿种子每个方向的停止原因。
- `trace_streamlines(field, seeds, *, origin=(0, 0), spacing=(1, 1), step=None, max_steps=1024, direction='both')` 从种子追踪流线，返回 (list_of_polylines, stop_codes)。

<a id="sindre_cgal-subdivision"></a>

## sindre_cgal.subdivision

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/subdivision.py)

- `mesh_subdivide_catmull_clark(mesh: tuple[Sequence, Sequence[Sequence[int]] | np.ndarray], k=1) -> tuple[np.ndarray, np.ndarray | list[list[int]]]` Subdivide a mesh with the Catmull Clark scheme.
- `mesh_subdivide_loop(mesh: VerticesFaces, k=1) -> VerticesFacesNumpy` Subdivide a mesh with the Loop scheme.
- `mesh_subdivide_sqrt3(mesh: VerticesFaces, k=1) -> VerticesFacesNumpy` Subdivide a mesh with the Sqrt3 scheme.

<a id="sindre_cgal-surface_approximation"></a>

## sindre_cgal.surface_approximation

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/surface_approximation.py)

- 类 `SurfaceApproximation` 原面标签、L2,1 代理法向、可选网格及提取状态。
- `approximate_surface_vsa(mesh, *, max_proxies, iterations=20, min_error_drop=0.0, seeding='hierarchical', reconstruct=False, subdivision_ratio=5.0, optimize_anchors=True)` 以 CGAL Variational Shape Approximation 拟合三角曲面的法向代理。

<a id="sindre_cgal-surface_cycle_topology"></a>

## sindre_cgal.surface_cycle_topology

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/surface_cycle_topology.py)

- 类 `SurfaceCycleTopology` 复用单个连通、闭合、定向流形三角网格的拓扑索引。
  - `__init__(self, vertices, faces)`
  - `is_contractible(self, cycle)` 检测闭合边路径能否在网格曲面上连续收缩到一点。
  - `get_shortest_noncontractible_cycle(self, *, base_vertex=None)` 返回边数最少的不可收缩环（原顶点行号，首尾相同）。

<a id="sindre_cgal-surface_differentials"></a>

## sindre_cgal.surface_differentials

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/surface_differentials.py)

- `fit_surface_jet(points, normal, *, degree=2, order=2)` 返回 (origin, frame, coefficients, condition_number)。

<a id="sindre_cgal-surface_ridges"></a>

## sindre_cgal.surface_ridges

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/surface_ridges.py)

- 类 `RidgeType` CGAL 原生曲线类型，与返回的类型数组值对应。
- `get_surface_ridges(mesh, curvatures, extremalities, maximal_directions, minimal_directions, *, kind='max', ridge_tests=None)` 在带边界或封闭的有向流形三角网格上追踪 CGAL 脊线。

<a id="sindre_cgal-tetrahedral_complex"></a>

## sindre_cgal.tetrahedral_complex

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/tetrahedral_complex.py)

- `get_tetrahedral_incidence(vertices, cells)` 返回已有共形四面体网格的有向面、邻接和边星，不重建网格。

<a id="sindre_cgal-tetrahedral_remeshing"></a>

## sindre_cgal.tetrahedral_remeshing

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/tetrahedral_remeshing.py)

- `remesh_tetrahedra(vertices, tetrahedra, target_edge_length, *, labels=None, iterations=1, remesh_boundaries=False, fixed_vertex_indices=None)` 等向重网格化已有体网格，返回 (顶点, 四面体, 材料编号)。固定点用输入顶点行号指定，保留坐标，不保留输出编号。

<a id="sindre_cgal-transport_reconstruction"></a>

## sindre_cgal.transport_reconstruction

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/transport_reconstruction.py)

- `reconstruct_pointset_2d(points, *, masses=None, target_vertices=None, max_collapses=None, wasserstein_tolerance=None, relocation_steps=0)` 返回 (vertices, edges, isolated, source_rows, stats)；可表示开放曲线、点和分支。

<a id="sindre_cgal-triangle_envelope"></a>

## sindre_cgal.triangle_envelope

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/triangle_envelope.py)

- 类 `EnvelopeProjection` XY 投影图的顶点、边邻接和源面索引。
- 类 `TriangleEnvelope3` 由一组三维三角形建立按 z 取极值的原生 CGAL 包络图。
  - `__init__(self, vertices, faces, *, upper=False)`
  - `evaluate(self, xy)` 返回 (z, dimension, source_offsets, source_ids)。
  - `get_projected_geometry(self)` 二维顶点和每边 (start,end,left_face,right_face)，左/右依起止方向。

<a id="sindre_cgal-triangulation"></a>

## sindre_cgal.triangulation

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/triangulation.py)

- `delaunay_triangulation(points: list[Point]) -> FacesNumpy` Construct a Delaunay triangulation from a set of points.
- `constrained_delaunay_triangulation(boundary: list[Point], points=None, holes=None, curves=None) -> VerticesFacesNumpy` 约束 Delaunay 三角剖分，自动精确拆分相交线约束。
- `conforming_delaunay_triangulation(boundary, points=None, holes=None, curves=None) -> VerticesFacesNumpy` 保留同样的边界、孔环与普通约束，允许插点以满足 Delaunay 条件。
- `refined_delaunay_mesh(boundary, points=None, holes=None, curves=None, maxlength=None, is_optimized=False, *, min_angle: float | None=None) -> VerticesFacesNumpy` Construct a refined Delaunay mesh.

<a id="sindre_cgal-types"></a>

## sindre_cgal.types

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/types.py)

本模块提供类型别名等支撑，请参阅源码。


<a id="sindre_cgal-volume_meshing"></a>

## sindre_cgal.volume_meshing

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/volume_meshing.py)

- `tetrahedralize_closed_surface(mesh, *, cell_size, facet_size=None, facet_distance=None, edge_size=None, facet_angle=25.0, cell_radius_edge_ratio=3.0, feature_angle=60.0, max_vertices=200000, seed=0)` 将一个外向、无自交的闭合三角壳体离散成三维四面体。

<a id="sindre_cgal-voronoi_2"></a>

## sindre_cgal.voronoi_2

[源码与参数说明](https://github.com/SindreYang/sindre_cgal/blob/releases/pypi-v1.0.1/src/sindre_cgal/voronoi_2.py)

- 类 `VoronoiGeometry` 有限几何及原始站点的 NumPy 连接表。
- 类 `VoronoiDiagram2` 构建欧氏点站点 Voronoi 图，允许零个点或共线输入。
  - `__init__(self, points)`
  - `get_geometry(self)` 返回 VoronoiGeometry；坐标 float64，索引 int32。
  - `locate(self, queries)` 返回 (dimensions, offsets, site_ids)，查询全部等距最近代表站点。
