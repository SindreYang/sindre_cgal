# 已有 Python 算法入口的包数（CGAL 6.2.1）

以 [官方 126 个包与基线索引](cgal-6.2.1-package-inventory.md) 为起点，扣除三个已明确排除的显示包，在范围内共 123 个。首轮逐包核对 123/123；这不是功能实现率。

按「有至少一个可从 Python 调用的原生算法」的口径，本分支保守核实 **112/123（91.1%）**：基线 14 个、扩充组另外 98 个。保留同名包的去重，不把 C++ 内部依赖、计划条目或一个包里的多个功能重复计数。部分包可能尚有未计入的可用入口，包数量本身不等于函数覆盖、Python 行覆盖或双平台验收率。

算法及功能模式覆盖率另外按 [算法完整性专项](cgal-algorithm-completeness.md) 统计；未完成分母审计前不报告全库算法百分比。

基线 14 个：`Straight_skeleton_2`、`Triangulation_2`、`Mesh_2`、`Alpha_wrap_3`、`Poisson_surface_reconstruction_3`、`Polygon_mesh_processing`、`PMP_Boolean_operations`、`PMP_Remeshing`、`PMP_Mesh_repair`、`Subdivision_method_3`、`Surface_mesh_shortest_path`、`Surface_mesh_skeletonization`、`Point_set_processing_3`、`AABB_tree`。基线 CI 的 Windows/Linux 各 144 项只验证原基线，不代表扩充分支。

| 扩充后另计的包 | 已有入口说明 |
|---|---|
| `Convex_hull_2` | point_geometry.convex_hull_indices (二维) |
| `Convex_hull_3` | point_geometry.convex_hull_indices (三维) |
| `Triangulation_3` | point_geometry.tetrahedralize_points（Delaunay / regular） |
| `Spatial_searching` | spatial.PointKDTree |
| `Boolean_set_operations_2` | planar_polygons 的二维布尔 |
| `Polygon_repair` | planar_polygons.repair_polygon |
| `Surface_mesh_segmentation` | 曲面形状直径及分割 |
| `Surface_mesh_parameterization` | 曲面 UV 展平 |
| `Surface_mesh_deformation` | 控制点曲面形变 |
| `Surface_mesh_simplification` | simplification.simplify_mesh |
| `Advancing_front_surface_reconstruction` | reconstruction.advancing_front_surface_reconstruction |
| `Interpolation` | interpolation.NaturalNeighborInterpolator2D |
| `Barycentric_coordinates_2` | interpolation.get_polygon_barycentric_coordinates |
| `Alpha_shapes_2` | alpha_shape.AlphaShape2D |
| `Alpha_shapes_3` | alpha_shape.AlphaShape3D |
| `Polyline_simplification_2` | polylines.simplify_planar_polylines |
| `Scale_space_reconstruction_3` | reconstruction.scale_space_surface_reconstruction |
| `Shape_detection` | shape_detection.detect_pointset_planes / shape_ransac.detect_pointset_shapes_ransac |
| `Kernel_23` | geometry_primitives.get_orientation / get_circumball_side |
| `Bounding_volumes` | geometry_primitives.get_min_enclosing_ball / get_min_bounding_rectangle |
| `Principal_component_analysis` | geometry_primitives.fit_pointset_line / fit_pointset_plane |
| `Minkowski_sum_2` | planar_polygons.minkowski_sum（凹环与孔） |
| `Inscribed_areas` | planar_optimization 最大面积/周长内接 k 边形和最大轴对齐空矩形 |
| `Cone_spanners_2` | spanners.get_cone_graph（Theta / Yao） |
| `Optimal_bounding_box` | geometry_primitives.get_oriented_bounding_box（三维点集） |
| `Frechet_distance` | polylines 连续 Fréchet 阈值与误差区间（二维／三维） |
| `Triangulation_on_sphere_2` | point_geometry.get_spherical_delaunay（原点行号、实面与补拓扑面） |
| `Partition_2` | planar_polygons.partition_polygon（单调、近似凸、最少凸片） |
| `Surface_sweep_2` | planar_segments 相交判定、交点事件及线段切分 |
| `Snap_rounding_2` | planar_segments.snap_round_segments（普通、迭代） |
| `Visibility_2` | planar_polygons.get_visibility_polygon（带孔可见域，支持边界视点） |
| `Periodic_2_triangulation_2` | point_geometry.get_periodic_delaunay（二维三角形和整数偏移） |
| `Periodic_3_triangulation_3` | point_geometry.get_periodic_delaunay（三维四面体和整数偏移） |
| `Weights` | geometry_weights 局部余切等数值权重和区域面积 |
| `Polytope_distance_d` | geometry_primitives.get_convex_hull_distance（高维凸包见证点和支撑点） |
| `Isosurfacing_3` | isosurfacing.get_grid_isosurface（规则格点，Marching Cubes / Dual Contouring） |
| `Jet_fitting_3` | surface_differentials.fit_surface_jet（主曲率、方向，与三四阶系数） |
| `Ridges_3` | surface_ridges.get_surface_ridges（最大、最小和 crest 脊线） |
| `Tetrahedral_remeshing` | tetrahedral_remeshing.remesh_tetrahedra（多材料体网格等向重划） |
| `Apollonius_graph_2` | apollonius.ApolloniusGraph2（加性加权最近站点与邻接） |
| `Mesh_3` | volume_meshing.tetrahedralize_closed_surface（闭合壳体体网格） |
| `Alpha_wrap_2` | alpha_wrapping.alpha_wrap_2d（二维点、线段、三角面汤包络） |
| `Segment_Delaunay_graph_2` | segment_delaunay.SegmentDelaunayGraph2（欧氏线段/点最近站点与邻接） |
| `Box_intersection_d` | box_intersection.get_box_overlap_pairs（1 至 4 维轴对齐盒批量相交） |
| `Barycentric_coordinates_3` | barycentric_coordinates_3 四面体与闭合三角笼坐标 |
| `Hyperbolic_triangulation_2` | hyperbolic_triangulation.get_hyperbolic_delaunay（Poincaré 圆盘） |
| `Orthtree` | point_orthtree.partition_points（四叉树、八叉树点分区） |
| `Spatial_sorting` | spatial_sorting.get_spatial_sort_order（Hilbert、多尺度排序） |
| `Convex_decomposition_3` | convex_decomposition.decompose_convex_pieces（单壳体精确凸分解） |
| `Skin_surface_3` | skin_surface.generate_skin_surface（加权球 Skin Surface 与球并集） |
| `Circular_kernel_2` | circular_intersections（圆、直线和有向圆弧交集） |
| `Interval_skip_list` | interval_index.IntervalIndex（一维动态区间查询） |
| `Minkowski_sum_3` | solid_minkowski.get_minkowski_sum（闭壳体精确三维和） |
| `Circular_kernel_3` | spherical_intersections（三维球、平面、直线/线段及圆交集） |
| `Generator` | simplex_sampling（三角面和四面体加权采样） |
| `Constrained_triangulation_3` | constrained_tetrahedralization.get_constrained_tetrahedralization（闭壳约束 Delaunay 剖分） |
| `Point_set_2` | planar_point_set.PlanarPointSet（可更新的二维三角形／矩形范围查询） |
| `Stream_lines_2` | streamlines.trace_streamlines（二维向量场种子流线追踪） |
| `Periodic_3_mesh_3` | periodic_volume_meshing.generate_periodic_volume_mesh（周期标量场体网格） |
| `Triangulation` | high_dimensional_geometry.get_delaunay_triangulation（4～8 维） |
| `SearchStructures` | box_index.BoxIndex（2～4 维点到盒索引） |
| `Voronoi_diagram_2` | voronoi_2.VoronoiDiagram2（平面点站点 Voronoi） |
| `Classification` | geometry_classification 的点云局部谱特征和 ETHZ 随机森林 |
| `Optimal_transportation_reconstruction_2` | transport_reconstruction.reconstruct_pointset_2d（加权点到曲线图） |
| `Kernel_d` | kernel_d_predicates 高维单纯形、仿射秩、外接球与距离谓词 |
| `Segment_Delaunay_graph_Linf_2` | SegmentDelaunayGraph2(metric="linf")（Chebyshev 线段／点站点） |
| `Envelope_2` | segment_envelope.get_segment_envelope（二维线段上下包络） |
| `Surface_mesh_topology` | surface_cycle_topology.SurfaceCycleTopology（闭壳边环同伦与不可收缩环） |
| `Envelope_3` | triangle_envelope.TriangleEnvelope3（三角面投影上下包络） |
| `Surface_mesh_approximation` | surface_approximation.approximate_surface_vsa（曲面面代理、可选几何重建） |
| `Shape_regularization` | shape_regularization（三维平面与有序二维轮廓规则化） |
| `Arrangement_on_surface_2` | segment_arrangement.SegmentArrangement2（线段排列、面拓扑及定位） |
| `Set_movable_separability_2` | planar_mold_casting（单模平移脱模方向与出口边） |
| `Polygon` | polygon_queries（简单性、凸性、有向面积、点所在侧） |
| `Heat_method_3` | intrinsic_geodesics.get_intrinsic_heat_geodesic_distances（CGAL 内蕴 Delaunay 热法） |
| `Nef_2` | planar_nef.PlanarNefSet（保留开闭、无界与低维交集） |
| `Nef_3` | spatial_nef.SpatialNefSet（三维精确半空间集合与分层成员） |
| `Algebraic_kernel_d` | algebraic_roots.get_real_root_intervals（精确一元实根区间与重数） |
| `Linear_cell_complex` | hexahedral_complex.get_hexahedral_incidence（六面体有向拼合与边界） |
| `Matrix_search` | sorted_pair_sums.get_pair_sum_lower_bound（隐式有序配对和矩阵） |
| `Modular_arithmetic` | lattice_volumes.get_lattice_simplex_volumes（整数晶格精确归一化体积） |
| `QP_solver` | halfspace_projection.project_points_to_halfspaces（闭半空间交集精确投影） |
| `Surface_mesh` | polygon_mesh_connectivity.get_polygon_mesh_connectivity（混合多边形网格半边拓扑） |
| `BGL` | mesh_seams.cut_mesh_seams（沿原网格边切缝并返回两侧来源） |
| `Polynomial` | polynomial_algorithms（精确一元多项式 GCD 与无平方分解） |
| `Algebraic_foundations` | canonical_hyperplanes.get_hyperplane_keys（精确直线／平面本原系数） |
| `Miscellany` | edge_threshold_components.get_edge_threshold_components（几何边连通扫描） |
| `Number_types` | point_distance_bounds（点对距离认证区间和精确阈值比较） |
| `Combinatorial_map` | polygon_gluings.analyze_polygon_edge_gluings（抽象可定向多边形粘接） |
| `Generalized_map` | generalized_polygon_gluings.analyze_generalized_polygon_gluings（含非可定向扭转的粘接） |
| `TDS_2` | planar_edge_flip.flip_planar_triangulation_edge（指定内边翻转） |
| `TDS_3` | tetrahedral_complex.get_tetrahedral_incidence（已有四面体的原生邻接和边星） |
| `Polyhedron` | polyhedral_facet_split.split_polyhedral_facet（保留来源的指定凸面拆分） |
| `HalfedgeDS` | halfedge_face_join.join_coplanar_faces（合并共享边两侧的共面多边形） |
| `SMDS_3` | material_interfaces.get_material_interfaces（已有四面体的材料界面与交汇边） |
| `Periodic_4_hyperbolic_triangulation_2` | bolza_triangulation.get_bolza_delaunay（闭合属二曲面的周期 Delaunay） |
| `Triangulation_on_hyperbolic_surface_2` | hyperbolic_surface.triangulate_genus2_hyperbolic_domain（可变度量属二曲面的精确剖分） |
| `Nef_S2` | convex_spherical_intersection.intersect_convex_spherical_polygons（经精确认证的单次凸球面求交） |

当新增算法属于已计入的包时，更新[稳定功能覆盖台账](stable-cgal-coverage.md)，但这里的分子不变。补齐稳定功能范围后对扩充分支的准确提交在 Windows/Linux x64、Python 3.12 [集中验收](cgal-expansion-acceptance.md)。
