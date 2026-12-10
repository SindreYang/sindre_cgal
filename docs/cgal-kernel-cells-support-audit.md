# 内核、胞腔、几何优化与支持包核对

对照 `956455c0ed88c66cb1d753a8e682b79baf906a54` 的 53 个源码文件及官方手册。只记录重复、缺口及内部依赖，不代表实现或验收。

| 官方包 | 核对结论 |
|---|---|
| [Algebraic_foundations](https://doc.cgal.org/latest/Algebraic_foundations/index.html) | 已接 `get_hyperplane_keys`，分数分解、整数 GCD 与整除给出精确平面去重键，不暴露模板概念。 |
| [Number_types](https://doc.cgal.org/latest/Number_types/index.html) | 已接 `point_distance_bounds`，原生 MP_Float／区间给出距离的可认证界与精确阈值判别；不暴露内核数值类。 |
| [Modular_arithmetic](https://doc.cgal.org/latest/Modular_arithmetic/index.html) | `lattice_volumes` 直接用 CGAL 模剩余及 CRT 算精确晶格单纯形体积，不外露任意模数类。 |
| [Polynomial](https://doc.cgal.org/latest/Polynomial/index.html) | 已接精确一元多项式 GCD 和无平方分解，不外露模板容器。 |
| [Algebraic_kernel_d](https://doc.cgal.org/latest/Algebraic_kernel_d/index.html) | 已有 `algebraic_roots.get_real_root_intervals` 的一元实根隔离与重数，不外露多元代数对象或通用 solver。 |
| [Matrix_search](https://doc.cgal.org/latest/Matrix_search/index.html) | 已有 `get_pair_sum_lower_bound`：不物化有序配对和矩阵并返回最小可行和值及见证。 |
| [QP_solver](https://doc.cgal.org/latest/QP_solver/index.html) | 已接半空间交集的精确欧氏投影和稀疏约束见证，不开放通用 LP/QP 求解器。 |
| [Kernel_23](https://doc.cgal.org/latest/Kernel_23/index.html) | 已有 EPICK/EPECK，补基础批量谓词与几何交集，已公开网格查询不重做。 |
| [Kernel_d](https://doc.cgal.org/latest/Kernel_d/index.html) | 已有 `kernel_d_predicates` 的 4～64 维仿射秩、单纯形/外接球谓词和距离比较；不外露 C++ 内核或代数容器。 |
| [Circular_kernel_2](https://doc.cgal.org/latest/Circular_kernel_2/index.html) | 已有 `circular_intersections` 中的圆交、直线圆交和圆弧交（可返回重叠弧），未暴露曲边排列。 |
| [Circular_kernel_3](https://doc.cgal.org/latest/Circular_kernel_3/index.html) | 已有 `spherical_intersections` 球交、平面球交、直线/线段球交、圆球交；三维弧交暂未暴露。 |
| [Polyhedron](https://doc.cgal.org/latest/Polyhedron/index.html) | 已有 Polyhedron_3 转换与 Poisson 内部使用，不另建容器。 |
| [HalfedgeDS](https://doc.cgal.org/latest/HalfedgeDS/index.html) | 半边表示在内部；请求拓扑时返回索引。 |
| [Combinatorial_map](https://doc.cgal.org/latest/Combinatorial_map/index.html) | 已有 `analyze_polygon_edge_gluings`，原生粘接输入指定的多边形有向边，输出抽象胞腔轨道、边界环、可定向拓扑族；不暴露容器句柄。 |
| [Generalized_map](https://doc.cgal.org/latest/Generalized_map/index.html) | 不可定向组合结构为依赖；实际算法须区分适用域。 |
| [Linear_cell_complex](https://doc.cgal.org/latest/Linear_cell_complex/index.html) | 已有 `get_hexahedral_incidence`：验证原生六面体胞腔拼合，返回共享面和外边界、所有者及定向；不外露通用容器或空间分区。 |
| [Nef_3](https://doc.cgal.org/latest/Nef_3/index.html) | 已有 `SpatialNefSet` 从开闭半空间构造并组合三维集合，精确区分低维、开闭和无界成员；不重复普通网格布尔。 |
| [Convex_decomposition_3](https://doc.cgal.org/latest/Convex_decomposition_3/index.html) | 已有 `convex_decomposition.decompose_convex_pieces` 的单闭壳精确凸分解与体积验证；多壳及体内分区仍未暴露。 |
| [Minkowski_sum_3](https://doc.cgal.org/latest/Minkowski_sum_3/index.html) | 已有 `solid_minkowski.get_minkowski_sum` 的闭壳精确 Minkowski 和，复用壳验证；不是并集，不暴露无界或多壳输出。 |
| [Ridges_3](https://doc.cgal.org/latest/Ridges_3/index.html) | `surface_ridges.get_surface_ridges` 已从给定主曲率、主方向与导数提取脊线；脐点检测暂未暴露。 |
| [Jet_fitting_3](https://doc.cgal.org/latest/Jet_fitting_3/index.html) | Jet 平滑仍归点集处理；`surface_differentials.fit_surface_jet` 已提供主曲率、主方向和三四阶 Monge 系数。 |
| [Stream_lines_2](https://doc.cgal.org/latest/Stream_lines_2/index.html) | 已有 `streamlines.trace_streamlines` 的二维规则向量场种子流线；不含自动布种、显示或物理时间积分。 |
| [Classification](https://doc.cgal.org/latest/Classification/index.html) | 已有 `geometry_classification` 点云局部谱特征与 ETHZ 随机森林（输入原始标签编号、支持忽略行），不与无监督形状分割混用。 |
| [Bounding_volumes](https://doc.cgal.org/latest/Bounding_volumes/index.html) | 现有 AABB 不是最小包围圆、球、椭球或二维定向包围；共用包围体查询。 |
| [Inscribed_areas](https://doc.cgal.org/latest/Inscribed_areas/index.html) | 无最大面积/周长内接 k 边形；复用凸包并返回原点索引。 |
| [Polytope_distance_d](https://doc.cgal.org/latest/Polytope_distance_d/index.html) | 已有点到面距离；凸体之间的距离和两侧见证点未覆盖。 |
| [Principal_component_analysis](https://doc.cgal.org/latest/Principal_component_analysis/index.html) | PCA 法线和体积质心已有；补通用点/几何元的拟合线面与加权质心。 |
| [Optimal_bounding_box](https://doc.cgal.org/latest/Optimal_bounding_box/index.html) | 无 3D 优化定向包围盒；与包围体共用输出，不承诺精确全局最优。 |
| [STL_Extension](https://doc.cgal.org/latest/STL_Extension/index.html) | 通用容器、迭代器和模板设施，不公开。 |
| [BGL](https://doc.cgal.org/latest/BGL/index.html) | 已接 `cut_mesh_seams` 原生 Seam_mesh，保留原始索引及切缝两侧；通用图容器不外露。 |
| [Solver_interface](https://doc.cgal.org/latest/Solver_interface/index.html) | 外部 QP/MIP/稀疏求解适配依赖上层算法验 wheel；独立 QP 归 QP_solver。 |
| [Property_map](https://doc.cgal.org/latest/Property_map/index.html) | 点、法线和边约束已使用属性映射；保持数组输入，不公开映射容器。 |
| [Weights](https://doc.cgal.org/latest/Weights/index.html) | 热法内部用权重；可重用边/角权重的数值输出是独立用途，不重做求解器。 |
| [Cone_spanners_2](https://doc.cgal.org/latest/Cone_spanners_2/index.html) | 无 Theta/Yao 锥形稀疏图；候选输出边与权重，不包含绘图。 |
| [Circulator](https://doc.cgal.org/latest/Circulator/index.html) | 句柄和循环访问器是实现细节，必要时返回邻接索引。 |
| [Generator](https://doc.cgal.org/latest/Generator/index.html) | 已有 `simplex_sampling` 三角面按面积、四面体按体积采样，附来源索引和种子；其他分布未外露。 |
| [Miscellany](https://doc.cgal.org/latest/Miscellany/index.html) | 已接 `get_edge_threshold_components`，原生 Union_find 按几何边阈值求稳定连通分量，不包装通用容器。 |
| [Stream_support](https://doc.cgal.org/latest/Stream_support/index.html) | 流式读写及格式化不加，输入仍用原生数组。 |
