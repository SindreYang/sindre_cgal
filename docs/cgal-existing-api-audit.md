# 现有 Python 入口与原生实现对照

审计源：`2208a296edf5161b29003f2e615ea6f343e1eb8e`，CGAL `6.2.1`。扫描 `18` 个 Python 模块文件与其 C++ 实现，得到 16 个有公开顶层定义的模块、65 个顶层函数或类定义（同名重载只计一次，不含类方法）。这是入口清单，不是独立算法数或验收覆盖率。括号标为增量的入口尚未完成原生回归；其余有基线并不代表上游同包全部功能可用。

先以算法、输入、输出、约束与失败语义去重，核完既有与上游范围后才补缺口。不重复暴露相同语义，也不将内部使用误列为公开覆盖。

| 模块 | Python 入口 | 已定位的原生实现或组合语义 |
|---|---|---|
| [booleans](../src/compas_cgal/booleans.py) | `boolean_union_mesh_mesh`、`boolean_difference_mesh_mesh`、`boolean_intersection_mesh_mesh`、`split_mesh_mesh`、`boolean_union_mesh_mesh_with_edges`、`boolean_difference_mesh_mesh_with_edges`、`boolean_intersection_mesh_mesh_with_edges`、`boolean_union_mesh_mesh_with_face_source`、`boolean_difference_mesh_mesh_with_face_source`、`boolean_intersection_mesh_mesh_with_face_source`、`boolean_chain`、`boolean_chain_with_face_source`、`split_by_source`、`boolean_difference_mesh_meshes` | PMP_Boolean_operations：corefine_and_compute_union / difference / intersection、split；来源映射与链式调用是组合接口 |
| [geodesics](../src/compas_cgal/geodesics.py) | `heat_geodesic_distances`、`HeatGeodesicSolver`、`geodesic_isolines_split`、`geodesic_isolines`、`exact_geodesic_distances`、`exact_geodesic_distances_from_points`、`ExactGeodesicSolver` | Surface_mesh_shortest_path：精确路径及求解器；热测地线为本仓库自有实现，不计为 CGAL Heat_method_3 原生绑定；等值线复用 PMP 和图遍历 |
| [intersections](../src/compas_cgal/intersections.py) | `intersection_mesh_mesh` | PMP_Boolean_operations：intersection_polylines |
| [isolines](../src/compas_cgal/isolines.py) | `isolines` | Polygon_mesh_processing：refine_mesh_at_isolevel；BGL：split_graph_into_polylines（组合） |
| [measure](../src/compas_cgal/measure.py) | `mesh_area`、`mesh_volume`、`mesh_centroid` | Polygon_mesh_processing：area、volume、centroid；不重复提供同语义面积、体积、质心入口 |
| [meshing](../src/compas_cgal/meshing.py) | `trimesh_remesh`、`trimesh_dual` | PMP_Remeshing：isotropic_remeshing；BGL Dual 等组合；投影原生实现位于同文件 |
| [polylines](../src/compas_cgal/polylines.py) | `simplify_polylines`、`simplify_polyline`、`closest_points_on_polyline` | AABB_tree：线段最近点；simplify_polyline 是已有 simplify_polylines 的单条适配，不把两者视作两个原生算法 |
| [projection](../src/compas_cgal/projection.py) | `project_mesh_on_mesh`、`pull_mesh_on_mesh`、`project_points_on_mesh`、`pull_points_on_mesh` | AABB_tree：pmp_project 最邻近投影、pmp_pull 法线方向求交；网格版调用点版，不重复绑定 |
| [reconstruction](../src/compas_cgal/reconstruction.py) | `poisson_surface_reconstruction`、`pointset_outlier_removal`、`pointset_reduction`、`pointset_smoothing`、`pointset_normal_estimation` | Poisson_surface_reconstruction_3 与 Point_set_processing_3：Poisson、离群点、网格简化、Jet 平滑、PCA 法线及 MST 定向（组合） |
| [repair](../src/compas_cgal/repair.py) | `get_self_intersections`、`has_self_intersections`、`autorefine`、`alpha_wrap`、`alpha_wrap_points`、`clean_triangle_soup`、`orient_triangle_soup` | PMP_Mesh_repair：三角面相交与切分（基线），清理与绕序（增量）；Alpha_wrap_3：三角面包裹（基线）及点集包裹（增量） |
| [skeletonization](../src/compas_cgal/skeletonization.py) | `mesh_skeleton`、`mesh_skeleton_with_mapping` | Surface_mesh_skeletonization：Mean_curvature_flow_skeletonization；两入口分别含或不含映射 |
| [slicer](../src/compas_cgal/slicer.py) | `slice_mesh_planes` | Polygon_mesh_slicer：平面切片；上游包归属子项继续核对 |
| [spatial](../src/compas_cgal/spatial.py) | `TriangleAABBTree` | AABB_tree（增量）：复用树并返回最近面号、平方距离与有限线段命中的全部面号；与旧投影的输出区分 |
| [straight_skeleton_2](../src/compas_cgal/straight_skeleton_2.py) | `graph_from_skeleton_data`、`interior_straight_skeleton`、`interior_straight_skeleton_with_holes`、`offset_polygon`、`offset_polygon_with_holes`、`weighted_offset_polygon`、`extrude` | Straight_skeleton_2：内外骨架与偏移；CGAL 原生 extrude_skeleton；骨架图转换是适配 |
| [subdivision](../src/compas_cgal/subdivision.py) | `mesh_subdivide_catmull_clark`、`mesh_subdivide_loop`、`mesh_subdivide_sqrt3` | Subdivision_method_3：Catmull–Clark、Loop、Sqrt3 |
| [triangulation](../src/compas_cgal/triangulation.py) | `delaunay_triangulation`、`constrained_delaunay_triangulation`、`conforming_delaunay_triangulation`、`refined_delaunay_mesh` | Triangulation_2：Delaunay、CDT；Mesh_2：conforming、细化及组合入口使用的 Lloyd 步骤 |

## 最先核对的重叠边界

- AABB 最近点不是新算法：已有 `project_points_on_mesh`。增量 `TriangleAABBTree` 的差异仅是复用树、返回原始面号和平方距离。不存在需要再写的「普通点投影」缺口。
- 既有 `pull_points_on_mesh` 已提供按法线方向的点投影求交，不重做同语义接口；有限线段返回全部命中面号是不同的输入与返回合同。
- 三角剖分、Poisson、点云滤波、直骨架、网格细分、面积／体积／质心等已能定位到现有入口，后续只审查已公布算法中的具体未覆盖能力。
- 文件读写、应用交互等不加；底层数据结构的内部使用与用户真正需要的查询能力分开审计。

仍待完成：官方 126 包的算法级核对、许可证和依赖核对。此文件不作为允许开始新增接口的完成标记。

首批功能族逐项核对：[网格修复、布尔、重网格、Alpha Wrap、AABB](cgal-priority-package-audit.md)。

继续核对：[三角剖分、凸包和曲面简化](cgal-triangulation-hull-simplification-audit.md)。

继续核对：[点集、形状检测与重建](cgal-pointset-reconstruction-audit.md)。

继续核对：[曲面网格算法](cgal-surface-algorithms-audit.md)。

继续核对：[多边形、排列与包络](cgal-polygon-arrangement-audit.md)。

继续核对：[空间查询、Voronoi 与插值](cgal-spatial-interpolation-audit.md)。

继续核对：[高维与受限剖分、体网格](cgal-advanced-triangulation-meshing-audit.md)。

最后一批：[内核、胞腔、几何优化与支持包](cgal-kernel-cells-support-audit.md)。首轮核对 123/123；见[实施顺序](cgal-expansion-sequence.md)。
