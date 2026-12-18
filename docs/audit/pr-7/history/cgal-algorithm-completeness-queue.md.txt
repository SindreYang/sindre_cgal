# CGAL 6.2.1 算法与模式审计进度表

本表从仓库现有 126 包基线清单生成，官方范围见 [6.2.1 包清单](https://github.com/CGAL/cgal/blob/v6.2.1/Documentation/doc/Documentation/packages.txt)；本次未重新独立核对全部上游条目。它仅是专项逐包工作队列，不替代历史 [包级统计](cgal-binding-package-count.md)。方法与功能记录见 [算法完整性专项](cgal-algorithm-completeness.md)。

- 范围：123 个待算法/模式审计的包，3 个显示包沿用已确认排除。
- 当前：123 包均已做首次范围核对：6 包完成范围内审计，106 包部分核对，11 包维持明确排除，0 包未开始。台账记录 1378 个唯一模式 ID（已归并六条体网格重划旧别名，按尺寸场、单元选区、面／边／顶点约束及受限边平滑各记一次）；全库模式分母尚未建立。已有入口的历史包级统计为 112/123，不是算法覆盖率。
- 完成状态仅在该包官方公开能力已全部逐项列出、纳入/排除已确认、Python/C++ 证据和缺口台账齐全时更新。完成审计不等于完成实现或验收。
- P0 优先服务几何内核；P1 其他常用几何算法；P2 其余稳定功能。优先级不是排除理由。

| 官方包 ID | 优先级 | 模式审计状态 | 证据或备注 |
|---|---|---|---|
| Algebraic_foundations | P2 | 部分核对 | [数值支撑范围](cgal-algorithm-completeness-first-pass.md)，数论工具另列 |
| Number_types | P2 | 审计完成 | [数值支撑范围](cgal-algorithm-completeness-first-pass.md)，无独立几何模式 |
| Modular_arithmetic | P2 | 审计完成 | [源码证据](cgal-algorithm-completeness-first-pass.md)；仅数值支撑，无独立几何模式 |
| Polynomial | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Algebraic_kernel_d | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Matrix_search | P2 | 审计完成 | [公开范围及缺口](cgal-algorithm-completeness-first-pass.md#矩阵搜索) |
| QP_solver | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Kernel_23 | P1 | 部分核对 | [公开模式](cgal-algorithm-completeness-first-pass.md#基础线性几何谓词与距离) |
| Kernel_d | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Circular_kernel_2 | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Circular_kernel_3 | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Convex_hull_2 | P1 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#二维凸包) |
| Convex_hull_3 | P1 | 部分核对 | [三维凸包首批](cgal-algorithm-completeness-first-pass.md#三维凸包)，未穷举 |
| Convex_hull_d | P1 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Polygon | P1 | 部分核对 | 简单环／绕向和点侧谓词；见首批证据 |
| Polygon_repair | P1 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#二维多边形修复)，未穷举 |
| Boolean_set_operations_2 | P2 | 部分核对 | 直边正则布尔／成员关系；见首批证据 |
| Nef_2 | P2 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#二维-nef-集合) |
| Nef_S2 | P2 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Partition_2 | P2 | 部分核对 | [算法／验证谓词](cgal-algorithm-completeness-first-pass.md#二维多边形分区) |
| Straight_skeleton_2 | P1 | 部分核对 | [直骨架](cgal-algorithm-completeness-first-pass.md#二维直骨架与偏移)及[挤出](cgal-algorithm-completeness-first-pass.md#直骨架挤出)，上游包清单仅列直骨架，未穷举 |
| Minkowski_sum_2 | P2 | 部分核对 | [二维和与圆角偏移](cgal-algorithm-completeness-first-pass.md#二维-minkowski-和与圆角偏移) |
| Polyline_simplification_2 | P2 | 部分核对 | [拓扑保留简化](cgal-algorithm-completeness-first-pass.md#二维拓扑保留折线简化) |
| Frechet_distance | P2 | 部分核对 | [连续距离](cgal-algorithm-completeness-first-pass.md#连续-fréchet-距离) |
| Visibility_2 | P2 | 部分核对 | [求解器与查询模式](cgal-algorithm-completeness-first-pass.md#二维可见域) |
| Set_movable_separability_2 | P2 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Polyhedron | P2 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md#polyhedron-补充行为)，4项专有，另引用共有项 |
| HalfedgeDS | P2 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md#半边与多面体共有-euler-操作halfedgedspolyhedron)，共有5项仅计一次 |
| Surface_mesh | P1 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md#可编辑索引曲面网格surfacemesh)，10项；静态接口不等于持久网格 |
| Combinatorial_map | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Generalized_map | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Linear_cell_complex | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Nef_3 | P2 | 部分核对 | [公开模式](cgal-algorithm-completeness-first-pass.md#三维-nef 集合) |
| Convex_decomposition_3 | P2 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Minkowski_sum_3 | P2 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#三维-minkowski-和) |
| Arrangement_on_surface_2 | P2 | 部分核对 | [二维排列首批证据](cgal-algorithm-completeness-first-pass.md#二维排列首批源码证据)，未穷举 |
| Surface_sweep_2 | P2 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#二维曲线扫描) |
| Snap_rounding_2 | P2 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#二维像素网格舍入) |
| Envelope_2 | P2 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#二维包络) |
| Envelope_3 | P2 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#三维包络) |
| Triangulation_2 | P1 | 部分核对 | [二维三角剖分首批证据](cgal-algorithm-completeness-first-pass.md#二维三角剖分)，未穷举 |
| TDS_2 | P2 | 部分核对 | [公开模式](cgal-algorithm-completeness-first-pass.md#二维三角剖分拓扑数据结构) |
| Triangulation_on_sphere_2 | P1 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Periodic_2_triangulation_2 | P1 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Hyperbolic_triangulation_2 | P1 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Triangulation_on_hyperbolic_surface_2 | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Periodic_4_hyperbolic_triangulation_2 | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Triangulation_3 | P1 | 部分核对 | [公开模式](cgal-algorithm-completeness-first-pass.md#三维几何三角剖分) |
| TDS_3 | P2 | 部分核对 | [公开模式](cgal-algorithm-completeness-first-pass.md#三维三角剖分拓扑数据结构) |
| Constrained_triangulation_3 | P1 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Periodic_3_triangulation_3 | P1 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Triangulation | P1 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Alpha_shapes_2 | P1 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Alpha_shapes_3 | P1 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Segment_Delaunay_graph_2 | P2 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Segment_Delaunay_graph_Linf_2 | P2 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Apollonius_graph_2 | P2 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Voronoi_diagram_2 | P2 | 部分核对 | [原生模式证据](cgal-algorithm-completeness-first-pass.md) |
| Mesh_2 | P1 | 部分核对 | 二维细化／Gabriel／Lloyd；见首批证据 |
| Alpha_wrap_2 | P2 | 部分核对 | [输入、参数与带孔输出](cgal-algorithm-completeness-first-pass.md#二维-alpha-包裹) |
| Surface_mesher | P1 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Skin_surface_3 | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| SMDS_3 | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Mesh_3 | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Isosurfacing_3 | P2 | 部分核对 | [原生与组合等值面模式](cgal-algorithm-completeness-first-pass.md#alpha-wrap-与等值面补充核对)，未穷举 |
| Tetrahedral_remeshing | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Periodic_3_mesh_3 | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Alpha_wrap_3 | P0 | 部分核对 | [公开模式和示例边界](cgal-algorithm-completeness-first-pass.md#alpha-wrap-与等值面补充核对)，未验收 |
| Poisson_surface_reconstruction_3 | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Scale_space_reconstruction_3 | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Advancing_front_surface_reconstruction | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Polygonal_surface_reconstruction | P1 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Kinetic_space_partition | P2 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Kinetic_surface_reconstruction | P2 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Optimal_transportation_reconstruction_2 | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Polygon_mesh_processing | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| PMP_Boolean_operations | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| PMP_Remeshing | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| PMP_Mesh_repair | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Subdivision_method_3 | P1 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#三维曲面细分)，未穷举 |
| Surface_mesh_segmentation | P1 | 部分核对 | 形状直径／连通段及聚类标签；见首批证据 |
| Surface_mesh_simplification | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Surface_mesh_deformation | P0 | 部分核对 | [形变证据](cgal-algorithm-completeness-deformation.md)，未穷举 |
| Surface_mesh_parameterization | P1 | 部分核对 | 固定及自由边界／原生 Seam_mesh；见首批证据 |
| Surface_mesh_shortest_path | P1 | 部分核对 | [曲面精确最短路径](cgal-algorithm-completeness-first-pass.md#曲面精确最短路径)，未穷举 |
| Surface_mesh_skeletonization | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Surface_mesh_approximation | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Heat_method_3 | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Surface_mesh_topology | P1 | 部分核对 | [曲面路径与同伦](cgal-algorithm-completeness-first-pass.md#曲面网格拓扑) |
| Ridges_3 | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Jet_fitting_3 | P2 | 部分核对 | [局部 Jet 曲面拟合](cgal-algorithm-completeness-first-pass.md#局部-jet-曲面拟合) |
| Point_set_3 | P1 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Point_set_processing_3 | P1 | 部分核对 | [点集处理算法与选项](cgal-algorithm-completeness-first-pass.md#点集处理已实现模式与实际缺口)，未穷举 |
| Shape_detection | P2 | 部分核对 | [形状检测各输入与策略](cgal-algorithm-completeness-first-pass.md#形状检测ransac-与区域生长)，未穷举 |
| Shape_regularization | P2 | 部分核对 | [几何形状规则化](cgal-algorithm-completeness-first-pass.md#几何形状规则化) |
| Stream_lines_2 | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Classification | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Point_set_2 | P1 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Interval_skip_list | P2 | 部分核对 | [区间跳表](cgal-algorithm-completeness-first-pass.md#区间跳表) |
| Spatial_searching | P1 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| SearchStructures | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Box_intersection_d | P2 | 审计完成 | [公开范围及缺口](cgal-algorithm-completeness-first-pass.md#d-维盒相交) |
| AABB_tree | P0 | 部分核对 | [首批源码证据](cgal-algorithm-completeness-first-pass.md)，未穷举 |
| Orthtree | P1 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#空间正交树) |
| Spatial_sorting | P1 | 部分核对 | [公开排序与模式](cgal-algorithm-completeness-first-pass.md#空间排序) |
| Bounding_volumes | P1 | 部分核对 | [首批证据](cgal-algorithm-completeness-first-pass.md#包围体) |
| Inscribed_areas | P2 | 部分核对 | [平面内接极值](cgal-algorithm-completeness-first-pass.md#平面内接极值) |
| Polytope_distance_d | P2 | 部分核对 | [任意维凸多面体距离](cgal-algorithm-completeness-first-pass.md#任意维凸多面体距离) |
| Principal_component_analysis | P2 | 部分核对 | [主成分几何拟合](cgal-algorithm-completeness-first-pass.md#主成分几何拟合) |
| Optimal_bounding_box | P1 | 审计完成 | [公开范围及缺口](cgal-algorithm-completeness-first-pass.md#三维定向包围盒) |
| Interpolation | P1 | 部分核对 | 散点自然邻居／梯度插值；见首批证据 |
| Barycentric_coordinates_2 | P2 | 部分核对 | [坐标公式、策略与求值](cgal-algorithm-completeness-first-pass.md#二维广义重心坐标) |
| Barycentric_coordinates_3 | P2 | 部分核对 | [策略、边界与求值](cgal-algorithm-completeness-first-pass.md#三维重心坐标) |
| STL_Extension | P2 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| BGL | P2 | 部分核对 | [源码证据](cgal-algorithm-completeness-first-pass.md)；图切、拆折线和面选区；未穷举 |
| Solver_interface | P2 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Property_map | P2 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Weights | P1 | 部分核对 | [公开模式](cgal-algorithm-completeness-first-pass.md#局部几何权重) |
| Cone_spanners_2 | P2 | 部分核对 | [公开模式](cgal-algorithm-completeness-first-pass.md#二维锥图) |
| Circulator | P2 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| Generator | P2 | 部分核对 | [公开模式](cgal-algorithm-completeness-first-pass.md#随机几何与规则点生成) |
| Miscellany | P2 | 审计完成 | [源码证据](cgal-algorithm-completeness-first-pass.md)；仅通用工具，无独立几何模式 |
| Stream_support | P2 | 排除范围已核对 | [固定版本证据](cgal-algorithm-completeness-first-pass.md#历史排除范围核对)；不计入实现与验收 |
| GraphicsView | — | 排除 | 已确认不做显示 |
| CGAL_ipelets | — | 排除 | 已确认不做显示 |
| Basic_viewer | — | 排除 | 已确认不做显示 |
