# CGAL 6.2.1 包级覆盖基线（待进一步审计）

来源：[官方 6.2.1 Package Overview 源清单](https://github.com/CGAL/cgal/blob/v6.2.1/Documentation/doc/Documentation/packages.txt)。项目接口取自 `9be941dcdcdd4e0d7b376ea47bd5d5c1950e7b15`。表中「部分绑定」只代表列出的入口可在源码定位，不代表该包验收完成；「待审计」不等于未实现或排除。另见[现有 Python 入口与原生实现对照](cgal-existing-api-audit.md)。所有包的具体许可证与额外构建依赖尚需以对应上游清单逐项确认。

待审计 105；内部使用 4；部分绑定 14；排除 3。验收仅覆盖 Windows/Linux x64 CPython 3.12。基线 [CI 48249486762](https://github.com/SindreYang/sindre_cgal/actions/runs/48249486762) 双平台各通过 144 项；下述增量未计入基线。

| 类别 | 官方包 ID | 状态 | 对应接口或用途 | 仓库测试入口 |
|---|---|---|---|---|
| Arithmetic and Algebra | Algebraic_foundations | 待审计 | — | — |
| Arithmetic and Algebra | Number_types | 待审计 | — | — |
| Arithmetic and Algebra | Modular_arithmetic | 待审计 | — | — |
| Arithmetic and Algebra | Polynomial | 待审计 | — | — |
| Arithmetic and Algebra | Algebraic_kernel_d | 待审计 | — | — |
| Combinatorial Algorithms | Matrix_search | 待审计 | — | — |
| Combinatorial Algorithms | QP_solver | 待审计 | — | — |
| Geometry Kernels | Kernel_23 | 内部使用 | 内部 EPICK/EPECK，不等于公开谓词与构造覆盖 | — |
| Geometry Kernels | Kernel_d | 待审计 | — | — |
| Geometry Kernels | Circular_kernel_2 | 待审计 | — | — |
| Geometry Kernels | Circular_kernel_3 | 待审计 | — | — |
| Convex Hull Algorithms | Convex_hull_2 | 待审计 | — | — |
| Convex Hull Algorithms | Convex_hull_3 | 待审计 | — | — |
| Convex Hull Algorithms | Convex_hull_d | 待审计 | — | — |
| Polygons | Polygon | 待审计 | — | — |
| Polygons | Polygon_repair | 待审计 | — | — |
| Polygons | Boolean_set_operations_2 | 待审计 | — | — |
| Polygons | Nef_2 | 待审计 | — | — |
| Polygons | Nef_S2 | 待审计 | — | — |
| Polygons | Partition_2 | 待审计 | — | — |
| Polygons | Straight_skeleton_2 | 部分绑定 | straight_skeleton_2（骨架与偏移） | test_straight_skeleton_2_* |
| Polygons | Minkowski_sum_2 | 待审计 | — | — |
| Polygons | Polyline_simplification_2 | 待审计 | — | — |
| Polygons | Frechet_distance | 待审计 | — | — |
| Polygons | Visibility_2 | 待审计 | — | — |
| Polygons | Set_movable_separability_2 | 待审计 | — | — |
| Cell Complexes and Polyhedra | Polyhedron | 内部使用 | 内部 Polyhedron_3 类型与转换 | — |
| Cell Complexes and Polyhedra | HalfedgeDS | 待审计 | — | — |
| Cell Complexes and Polyhedra | Surface_mesh | 内部使用 | 多模块内部网格表示，不等于数据结构 API 覆盖 | — |
| Cell Complexes and Polyhedra | Combinatorial_map | 待审计 | — | — |
| Cell Complexes and Polyhedra | Generalized_map | 待审计 | — | — |
| Cell Complexes and Polyhedra | Linear_cell_complex | 待审计 | — | — |
| Cell Complexes and Polyhedra | Nef_3 | 待审计 | — | — |
| Cell Complexes and Polyhedra | Convex_decomposition_3 | 待审计 | — | — |
| Cell Complexes and Polyhedra | Minkowski_sum_3 | 待审计 | — | — |
| Arrangements | Arrangement_on_surface_2 | 待审计 | — | — |
| Arrangements | Surface_sweep_2 | 待审计 | — | — |
| Arrangements | Snap_rounding_2 | 待审计 | — | — |
| Arrangements | Envelope_2 | 待审计 | — | — |
| Arrangements | Envelope_3 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Triangulation_2 | 部分绑定 | triangulation.delaunay_triangulation / constrained_delaunay_triangulation | test_triangulation.py |
| Triangulations and Delaunay Triangulations | TDS_2 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Triangulation_on_sphere_2 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Periodic_2_triangulation_2 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Hyperbolic_triangulation_2 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Triangulation_on_hyperbolic_surface_2 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Periodic_4_hyperbolic_triangulation_2 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Triangulation_3 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | TDS_3 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Constrained_triangulation_3 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Periodic_3_triangulation_3 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Triangulation | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Alpha_shapes_2 | 待审计 | — | — |
| Triangulations and Delaunay Triangulations | Alpha_shapes_3 | 待审计 | — | — |
| Voronoi Diagrams | Segment_Delaunay_graph_2 | 待审计 | — | — |
| Voronoi Diagrams | Segment_Delaunay_graph_Linf_2 | 待审计 | — | — |
| Voronoi Diagrams | Apollonius_graph_2 | 待审计 | — | — |
| Voronoi Diagrams | Voronoi_diagram_2 | 待审计 | — | — |
| Mesh Generation | Mesh_2 | 部分绑定 | triangulation.conforming_delaunay_triangulation / refined_delaunay_mesh | test_triangulation.py |
| Mesh Generation | Alpha_wrap_2 | 待审计 | — | — |
| Mesh Generation | Surface_mesher | 待审计 | — | — |
| Mesh Generation | Skin_surface_3 | 待审计 | — | — |
| Mesh Generation | SMDS_3 | 待审计 | — | — |
| Mesh Generation | Mesh_3 | 待审计 | — | — |
| Mesh Generation | Isosurfacing_3 | 待审计 | — | — |
| Mesh Generation | Tetrahedral_remeshing | 待审计 | — | — |
| Mesh Generation | Periodic_3_mesh_3 | 待审计 | — | — |
| Mesh Generation | Alpha_wrap_3 | 部分绑定 | repair.alpha_wrap（三角面集合）；本分支新增 repair.alpha_wrap_points，待验收 | test_repair.py、test_alpha_wrap_points.py |
| Shape Reconstruction | Poisson_surface_reconstruction_3 | 部分绑定 | reconstruction.poisson_surface_reconstruction | test_reconstruction_poisson_surface_reconstruction.py |
| Shape Reconstruction | Scale_space_reconstruction_3 | 待审计 | — | — |
| Shape Reconstruction | Advancing_front_surface_reconstruction | 待审计 | — | — |
| Shape Reconstruction | Polygonal_surface_reconstruction | 待审计 | — | — |
| Shape Reconstruction | Kinetic_space_partition | 待审计 | — | — |
| Shape Reconstruction | Kinetic_surface_reconstruction | 待审计 | — | — |
| Shape Reconstruction | Optimal_transportation_reconstruction_2 | 待审计 | — | — |
| Polygon Mesh Processing | Polygon_mesh_processing | 部分绑定 | measure、isolines；网格测量、等值线及其他间接用途须按 API 拆分 | test_measure.py、test_isolines.py |
| Polygon Mesh Processing | PMP_Boolean_operations | 部分绑定 | booleans（布尔、split、来源映射）、intersections.intersection_mesh_mesh | test_booleans.py、test_intersections.py |
| Polygon Mesh Processing | PMP_Remeshing | 部分绑定 | meshing.trimesh_remesh | test_meshing.py |
| Polygon Mesh Processing | PMP_Mesh_repair | 部分绑定 | repair.get_self_intersections / has_self_intersections / autorefine；本分支新增 repair.clean_triangle_soup / orient_triangle_soup，待验收；其他修复函数待审计 | test_repair.py、test_soup_cleanup.py |
| Polygon Mesh Processing | Subdivision_method_3 | 部分绑定 | subdivision（Catmull-Clark、Loop、Sqrt3） | test_subdivision.py |
| Polygon Mesh Processing | Surface_mesh_segmentation | 待审计 | — | — |
| Polygon Mesh Processing | Surface_mesh_simplification | 待审计 | — | — |
| Polygon Mesh Processing | Surface_mesh_deformation | 待审计 | — | — |
| Polygon Mesh Processing | Surface_mesh_parameterization | 待审计 | — | — |
| Polygon Mesh Processing | Surface_mesh_shortest_path | 部分绑定 | geodesics.exact_geodesic_distances / exact_geodesic_distances_from_points | test_geodesics_exact*.py |
| Polygon Mesh Processing | Surface_mesh_skeletonization | 部分绑定 | skeletonization.mesh_skeleton / mesh_skeleton_with_mapping | test_skeletonization.py |
| Polygon Mesh Processing | Surface_mesh_approximation | 待审计 | — | — |
| Polygon Mesh Processing | Heat_method_3 | 待审计 | — | — |
| Polygon Mesh Processing | Surface_mesh_topology | 待审计 | — | — |
| Point Set Processing | Ridges_3 | 待审计 | — | — |
| Point Set Processing | Jet_fitting_3 | 待审计 | — | — |
| Point Set Processing | Point_set_3 | 待审计 | — | — |
| Point Set Processing | Point_set_processing_3 | 部分绑定 | reconstruction（法线、离群点、简化、平滑） | test_reconstruction_pointset_* |
| Point Set Processing | Shape_detection | 待审计 | — | — |
| Point Set Processing | Shape_regularization | 待审计 | — | — |
| Point Set Processing | Stream_lines_2 | 待审计 | — | — |
| Point Set Processing | Classification | 待审计 | — | — |
| Spatial Searching and Sorting | Point_set_2 | 待审计 | — | — |
| Spatial Searching and Sorting | Interval_skip_list | 待审计 | — | — |
| Spatial Searching and Sorting | Spatial_searching | 待审计 | — | — |
| Spatial Searching and Sorting | SearchStructures | 待审计 | — | — |
| Spatial Searching and Sorting | Box_intersection_d | 待审计 | — | — |
| Spatial Searching and Sorting | AABB_tree | 部分绑定 | 原有 polylines.closest_points_on_polyline；本分支新增 spatial.TriangleAABBTree 的最近点与线段面号查询，待验收 | test_polylines.py、test_spatial.py |
| Spatial Searching and Sorting | Orthtree | 待审计 | — | — |
| Spatial Searching and Sorting | Spatial_sorting | 待审计 | — | — |
| Geometric Optimization | Bounding_volumes | 待审计 | — | — |
| Geometric Optimization | Inscribed_areas | 待审计 | — | — |
| Geometric Optimization | Polytope_distance_d | 待审计 | — | — |
| Geometric Optimization | Principal_component_analysis | 待审计 | — | — |
| Geometric Optimization | Optimal_bounding_box | 待审计 | — | — |
| Interpolation | Interpolation | 待审计 | — | — |
| Interpolation | Barycentric_coordinates_2 | 待审计 | — | — |
| Interpolation | Barycentric_coordinates_3 | 待审计 | — | — |
| Support Library | STL_Extension | 待审计 | — | — |
| Support Library | BGL | 内部使用 | Dual、split_graph_into_polylines 等；公共算法待审计 | — |
| Support Library | Solver_interface | 待审计 | — | — |
| Support Library | Property_map | 待审计 | — | — |
| Support Library | Weights | 待审计 | — | — |
| Support Library | Cone_spanners_2 | 待审计 | — | — |
| Support Library | Circulator | 待审计 | — | — |
| Support Library | Generator | 待审计 | — | — |
| Support Library | Miscellany | 待审计 | — | — |
| Support Library | Stream_support | 待审计 | — | — |
| Visualization | GraphicsView | 排除 | 用户明确不做显示或可视化 | — |
| Visualization | CGAL_ipelets | 排除 | 用户明确不做显示或可视化 | — |
| Visualization | Basic_viewer | 排除 | 用户明确不做显示或可视化 | — |
