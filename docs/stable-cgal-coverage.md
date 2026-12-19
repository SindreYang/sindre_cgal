# sindre_cgal 稳定功能覆盖计划

目标：CGAL 官方成熟、通用、有实际价值的算法尽可能完整覆盖；不是机械绑定所有模板。以 [官方包清单](https://doc.cgal.org/latest/Manual/packages.html) 为准逐包建立可追踪台账。当前目标编译基线 CGAL 6.2.1（最新正式稳定版），源码下载固定官方 SHA256，独立版本缓存；不采用 6.3 Beta。基线与扩充项的验证分开记录；扩充分支仍待双平台全量回归。

开发与验收统一遵循根目录 [AGENTS.md](../AGENTS.md)。

状态：已有 = 上游存在接口、未重新验收；新增待验 = 已实现，但尚未完成对应的完整验收；待补 = 尚未完成。以下为首批功能族台账，不是完整包级审计。

完整覆盖审计必须以固定 CGAL 版本逐包展开，记录官方包名、稳定公开 API、对应 Python 接口、状态、测试证据、许可证及排除理由。覆盖状态不得仅按功能族名称统计；未经完整审计不得宣称全覆盖。

| 功能族 | 已有 / 新增 | 后续补齐 |
|---|---|---|
| Kernel / arithmetic | 内部 EPICK/EPECK | 几何谓词、构造、精确数值 |
| Mesh repair | 三角面集合检测、autorefinement、带来源映射的非流形 soup 拆分新增待验 | soup 修复、退化清理、缝合、补洞、拓扑检测 |
| Boolean / corefinement | 布尔及面来源 | clip、split、corefine、体积语义 |
| Mesh processing | remeshing、measure | 属性、法线、连通体、距离、边界 |
| Alpha wrapping | 3D triangle soup 与点集绑定，点集待验 | 2D Alpha Wrap、真实模型形态误差 |
| Spatial searching | 部分投影 | AABB、射线、最近点、KD-tree |
| Triangulations | 二维部分 | 2D/3D Delaunay、约束、regular |
| Polygon / arrangement | 直骨架部分 | 多边形布尔、偏移、排列、Voronoi |
| Point set / reconstruction | 网格和分层降采样、WLOP、平滑、Poisson、推进前沿；加权 PCA 尺度空间重建 | 其他点云处理、尺度空间其他平滑方式、形状检测 |
| Surface algorithms | 测地线、细分、骨架；网格简化、参数化与变形已实现，待集中验收 | 专项复检、真实网格、Windows/Linux 全量回归 |
| Mesh generation | 部分 | Mesh_2、Mesh_3、四面体重划分 |
| Hull / optimization / interpolation | 待补 | 凸包、包围体、几何优化、插值 |
| Remaining official packages | 待逐包审计 | 明确纳入或排除理由 |

## 无承载网格的折线补片（已实现待验收）

- 审计项：REP-HOLE-POINTS。CGAL 6.2.1 [`triangulate_hole_polyline`](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/triangulate_hole.h#L804-L819) 对单个有序三维边界生成补片，不需要原网格。
- Python：`sindre_cgal.mesh_hole_filling.triangulate_hole_polyline` 返回输入点的三角面索引，支持可选闭合重复点，不改网格输入接口。按原坐标核对补片拓扑及自交；相邻第三点引导、细化和多环不在本接口范围。
- [回归](../tests/mesh/test_hole_polyline.py)：平面凹环、官方非平面四边形、绕序、闭合尾点、非法几何和资源上限。Linux/Windows CPython 3.12 wheel 原 PR 各通过 2048 项；整合轮包待验收。

## 验收要求

- 保留上游版权、许可及原有功能；逐包核对 CGAL GPL/LGPL/商业许可，不将 LGPL 封装视为底层授权豁免。
- 稳定公开 API 优先；实验性、废弃、内部实现和极小众算法暂不纳入，逐项记录理由。
- 原生三角面集合检测不经过 Surface_mesh 转换，避免输入面被隐式丢弃。退化面以 (i,i) 返回。
- autorefinement 开启迭代坐标舍入；无法消除相交时抛异常。输出不承诺流形、水密、原始边界或属性不变；这不是完整 solid repair。
- Windows/Linux CPython 3.12（不验收 macOS 或其他 Python 版本） 安装、原有回归、异常输入、真实模型及性能验收后才标记完成。
- 本次按要求升级 CGAL 至 6.2.1，保留原包名；独立包命名迁移与依赖清理后续处理。
- Alpha Wrap 是整体外壳重建，不作为无损局部修复；开放边界会被封闭。

- 输出检查覆盖顶点/面索引容量、越界面索引；回归覆盖非流形输入面编号、空输入及无效迭代参数。

## 当前 PR 与验收记录

- PR [#1](https://github.com/SindreYang/sindre_cgal/pull/1)：原生检测、autorefinement、Alpha Wrap 与 CGAL 6.2.1 配置已提交；未完成编译及算法验收。
- 提交 d82b4abe937d4055eb265679a53da1822c79c90b 的 [PR 检查](https://github.com/SindreYang/sindre_cgal/actions/runs/48241681048) 已通过；[构建 CI](https://github.com/SindreYang/sindre_cgal/actions/runs/48241678577) 首次核对时仍运行中。检查清单通过不等于原生编译或测试通过。
- Python 包名迁移、完整官方包清单审计、许可证逐包核对、真实模型回归尚未完成。

- [CGAL 6.2.1 逐包覆盖初表](cgal-6.2.1-package-inventory.md)：区分原有部分绑定、内部使用和仍待审计。功能与测试先集中提交，再统一回归 Windows/Linux x64 CPython 3.12。

## 点集既有入口修正（已实现待验收）

- CGAL 6.2.1：`pca_estimate_normals`、`compute_average_spacing`、`mst_orient_normals`。原 `pointset_normal_estimation` 的自动半径不再把 0 交给需要至少 2 邻居的原生函数，-1/1 拒绝，邻居数不超过可用点数。
- `poisson_surface_reconstruction_delaunay`：原 `poisson_surface_reconstruction` 先拒绝零法线和非有限输入，原生 false 或空输出显式报告失败。
- 用例：`tests/points/test_reconstruction_pointset_normal_estimation.py`、`tests/points/test_reconstruction_poisson_surface_reconstruction.py`。Windows/Linux Python 3.12 原生编译、用例执行和集中回归待进行。

## 二维网格细化角度（已实现待验收）

原 `refined_delaunay_mesh` 显式传入 `min_angle`，使用 CGAL 6.2.1 的平方正弦形状条件；未传入时保留旧默认。新增几何角度/非法参数回归，Windows/Linux Python 3.12 原生回归待执行。

## Catmull–Clark 混合多边形（已实现待验收）

沿用现有 Python 入口和 `CGAL::Subdivision_method_3::CatmullClark_subdivision`，支持变长面索引，正迭代输出四边形；零迭代返回输入副本而不是走四边形转换。新增混合面、零迭代、非法索引回归。Windows/Linux Python 3.12 尚未原生回归。

## 点集凸包与四面体剖分（已实现待验收）

CGAL 6.2.1 原生 `convex_hull_2`、`convex_hull_3`、`Delaunay_triangulation_3` 与 `Regular_triangulation_3` 已接入，保留原点索引，不重复绑定二维 Delaunay 或面约束剖分。见 `sindre_cgal.point_geometry` 与 `tests/points/test_point_geometry.py`。Windows/Linux Python 3.12 原生验收待执行。

## 三角网格逐元素量测与特征（已实现待验收）

CGAL 6.2.1 逐面面积、面/顶点法线、锐边和按边连通分量已接入现有 measure 模块。原总面积、体积和体质心不变。新增索引、退化、折角与分量用例，尚未执行集中原生验收。

## 三维离散点空间查询（已实现待验收）

CGAL 6.2.1 `Orthogonal_incremental_neighbor_search` 与 `Fuzzy_iso_box` 复用同一 KD 树。提供最近/最远邻、闭球与闭盒查询，返回原行号，重复点保留。不重复绑定三角面或折线最近点。Windows/Linux Python 3.12 集中回归未执行。

## 二维轮廓修复及面域布尔（已实现待验收）

CGAL 6.2.1 `Polygon_repair::repair` 及 `Polygon_set_2` 使用精确内核。支持奇偶/非零规则及并、交、差、异或，返回多分量与孔；沿用 NumPy，不影响三维网格布尔或直骨架。用例覆盖自交、绕数、孔及仅接触。Windows/Linux CPython 3.12 待集中验收。

## 精确测地路径输出（已实现待验收）

复用已有精确测地求解器与 CGAL 6.2.1 `shortest_path_points_to_source_points`，返回跨三角面路径点、长度和最近源序号。支持顶点与投影后的空间点，不重写距离场。用例覆盖跨面、投影和不可达；原生集中回归尚未执行。

## 封闭网格内外与表面 Hausdorff 距离（已实现待验收）

用 CGAL 6.2.1 `Side_of_triangle_mesh` 返回内、外、边界；`bounded_error_Hausdorff_distance` 与对称版本用于表面距离。共用测量模块的网格输入检查，不重复实现最近点。集中原生回归未执行。

## 形状直径与曲面分割（已实现待验收）

CGAL 6.2.1 `sdf_values`、`sdf_values_postprocessing`、`segmentation_from_sdf_values`。原单位和后处理归一化选项共享计算；已有逐面值可直接分割，无须重算。回归覆盖数值、逐面标签及异常输入；待 Windows/Linux Python 3.12 集中验收。

## 单连通开口曲面展平（已实现待验收）

CGAL 6.2.1 平均值、Tutte、离散保面积、离散保角、LSCM 共用 `parameterize_disk`；UV 保持原点序，明确要求单个拓扑圆盘，不隐式切缝。回归覆盖五种方案及不合格拓扑，待 Windows/Linux Python 3.12 集中执行。

## 控制点曲面形变（已实现待验收）

CGAL 6.2.1 原生 ARAP、Spokes-and-Rims、平滑旋转增强 ARAP 共用 `deform_mesh`，支持 ROI 和目标锚点，输出新坐标而不重连面。约束不一致与不可解须报错。待 Windows/Linux 3.12 集中回归。

## 三角网格减面（已实现待验收）

`simplification.simplify_mesh` 接入 CGAL 6.2.1 边折叠。保留边比例为目标值，拓扑和保护约束可能提前结束。默认固定开放边界，可用原顶点索引额外保护特征边；输出仍为 NumPy 顶点/三角面，索引重新压紧。它不是网格修复，不承诺不自交或绝对误差上限。CGAL Surface Mesh Simplification 为 GPL-3.0-or-later 或商业许可，发布前需核对。Linux x64 CPython 3.12.16 已原生编译该模块并通过 10 项针对性用例；Windows 和全量 wheel 集中回归待执行。

## 曲面骨架索引图（已实现待验收）

复用 CGAL 6.2.1 `Mean_curvature_flow_skeletonization`，`get_mesh_skeleton_graph` 返回骨架点、索引边、逐点原网格顶点分组；边为空也保留骨架点。两个既有端点接口保留返回样式，走同一求解器。前置检查拒绝开口、多连通分量、退化、非流形和孤立输入点；不作为自相交检测。Linux x64 CPython 3.12.16 原生编译及 10 项骨架专项用例已通过；Windows 和全量回归待执行。 新增 11 个显式原生模式：分阶段几何/完整收缩、局部坍缩/拆分/退化标记、中间网格/显式转图、居中、阈值、几何固定点和速度权重。原默认不变；阶段回归随 Linux 合包待验收。

## 无法线点云推进前沿重建（已实现待验收）

`reconstruction.advancing_front_surface_reconstruction` 直接绑定 CGAL 6.2.1，返回原始点行号的三角面，支持开口与闭合样本；不新增、不移动点，不把未用点当算法错误。不替换需要法线的原 Poisson 入口。拒绝重复、非有限及共线输入，不承诺水密或无孔。该 CGAL 包采用 GPL-3.0-or-later 或商业许可，发布前须核对。Linux x64 CPython 3.12.16 已原生编译，12 项新增用例及 15 项重建既有用例均通过。Windows 和全量 wheel 回归待执行。

## 二维自然邻域坐标与插值（已实现待验收）

`interpolation.NaturalNeighborInterpolator2D` 建一次 CGAL 6.2.1 Delaunay 索引，`natural_neighbor_coordinates_2` 用精确内核计算并归一化后转 float64。提供批量稀疏权重（原站点行号）、标量和多通道插值。凸包边可求值，凸包外不外推。CGAL Interpolation 采用 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16 原生编译及 10 项专项通过，Windows 和双平台全量验收待执行。

## 二维多边形重心坐标（已实现待验收）

`interpolation.get_polygon_barycentric_coordinates` 绑定 CGAL 6.2.1 平均值、Wachspress 和离散调和坐标；返回原环顺序的权重。平均值支持简单凹多边形，其他两种要求严格凸；边界可求值，域外为 NaN。与点集自然邻域及曲面 UV 展平不重复。Linux x64 CPython 3.12.16 原生编译并通过 11 项新增和 10 项自然邻域用例。Windows 和双平台全量回归待执行。

## 二维 Alpha Shape（已实现待验收）

`alpha_shape.AlphaShape2D` 复用 CGAL 6.2.1 的二维非加权 Delaunay 与 Alpha 谱。按平方半径查询三角面和边界，普通模式额外返回奇异边、孤立输入点；保留原 NumPy 行号。临界值为 float64 近似。不混同 Alpha Wrap，也不涵盖二维加权或三维 Alpha Shape。CGAL Alpha Shapes 2 采用 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16 原生编译及 11 项专项通过；Windows 和双平台全量回归待执行。

## 三维非加权 Alpha Shape（已实现待验收）

`alpha_shape.AlphaShape3D` 绑定 CGAL 6.2.1，查询四面体域、朝外三角边界及普通模式的奇异面、边、点；原始 NumPy 点索引不变。Alpha 为平方半径，剖分与临界值可复用；不同于 Alpha Wrap、单纯四面体剖分或修复。CGAL Alpha Shapes 3 采用 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16 原生编译，通过 11 项新增和 11 项二维回归。双平台全量回归待执行。

## 三维加权 Alpha Shape（已实现待验收）

`AlphaShape3D(points, weights=...)` 接入 CGAL 6.2.1 `Regular_triangulation_3` 的 Alpha Shape，沿用相同体元及边界查询。允许带符号的幂阈值；被遮蔽而未进入剖分的输入点用 `get_hidden_vertices` 单独报告，不误作孤立点。Linux x64 CPython 3.12.16 完成原生编译，10 项新增和 22 项既有 Alpha Shape 测试通过。双平台全量回归待执行。

## 二维加权 Alpha Shape（已实现待验收）

`AlphaShape2D(points, weights=...)` 绑定 CGAL 6.2.1 正则三角剖分，输入点行号不变，被遮蔽点可单独查询。接受非负幂阈值，精确平移权重和阈值规避 CGAL 内部负哨兵，不改变幂判定。普通模式保持原生可见孤立点语义。Linux x64 CPython 3.12.16 原生编译；10 项新增及 11 项二维非加权回归通过。Windows/Linux 全量回归待执行。

## 二维多折线保拓扑简化（已实现待验收）

`polylines.simplify_planar_polylines` 在 CGAL 6.2.1 共享约束三角剖分中联合简化开线与闭环，保护相互交会，误差限为原点到替代线段距离；非双向 Hausdorff。与既有逐线 Douglas–Peucker 独立。交点以精确内核处理，转 float64 时检查坍缩和新交会。CGAL Polyline Simplification 2 采用 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16 原生编译，11 项新增及 10 项既有折线回归通过。双平台全量回归待执行。

## 加权 PCA 尺度空间曲面重建（已实现待验收）

`reconstruction.scale_space_surface_reconstruction` 绑定 CGAL 6.2.1 的 [Scale-space Surface Reconstruction](https://github.com/CGAL/cgal/tree/v6.2.1/Scale_space_reconstruction_3)：以密度加权 PCA 平滑点集，再通过推进前沿建面。平滑点保留原始行号；可在原始点上复用三角面以保留输入细节。支持自动或手动邻域半径，以及对平滑后每条三角边限制长度。不是未平滑的既有推进前沿入口，也不替换 Poisson 或普通 Jet 平滑。允许开口，不承诺水密或无自交。CGAL Scale-space 与 Advancing Front 包采用 GPL-3.0-or-later 或商业许可。 Linux x64 CPython 3.12.16 原生编译，19 项新增（含 Bunny 实扫子样本）及 27 项已有重建回归均通过。独立运行全量 Bunny 点集（35,947 个点）得 71,879 个三角面，使用 35,944 个输入行，耗时约 1.7 秒；未用点保留在输出坐标。双平台全量回归待执行。

## 尺度空间 Alpha 建面（已实现待验收）

沿用 `reconstruction.scale_space_surface_reconstruction`，选择 `mesher="alpha_shape"` 切换到 CGAL 6.2.1 `Alpha_shape_mesher`。在同一加权 PCA 平滑点上选面，不修改点行号，也不引入第二个重建函数。Alpha 半径以坐标长度为单位，默认复用平滑半径；原始点与平滑点都必须不共面。原生普通模式为奇异面输出方向相反的双面；`force_manifold=True` 显式允许删面，并复检重复面、边绕序及顶点流形性。流形不代表水密或无自交。用于重建而非独立的 Alpha Shape 三维拓扑查询，也不同于 Alpha Wrap 包络；未承诺分壳元数据。CGAL Scale-space 与用于拓扑复检的 PMP Mesh Repair 均采用 GPL-3.0-or-later 或商业许可。 Linux x64 CPython 3.12.16 原生编译，并通过 17 项专项及 46 项既有重建用例。完整 Bunny 扫描（35,947 点）：默认普通模式输出 141,500 面（包含双面薄片），默认流形请求被拓扑复检拒绝；设置 `alpha_radius=0.005`（该模型坐标单位）后流形模式通过复检，输出 59,094 面。该半径是单模型实测参数，不是全局默认。双平台全量回归待执行。

## 点云自适应降采样与 WLOP（已实现待验收）

`reconstruction.get_pointset_hierarchy_indices` 绑定 CGAL 6.2.1 `hierarchy_simplify_point_set`，按簇内点数和表面变化自适应划分，返回原始点行号以同步筛选其他属性。它不修改坐标，也不指定保留比例；现有固定网格降采样入口不变。独立的 `reconstruction.pointset_wlop_regularization` 绑定 `wlop_simplify_and_regularize_point_set`，按比例采样，再优化为新坐标；可指定邻域、迭代次数和密度补偿。该模式不承诺原始行号或确定的输出顺序。两者均复用 [Point Set Processing 3](https://github.com/CGAL/cgal/tree/v6.2.1/Point_set_processing_3)，采用 GPL-3.0-or-later 或商业许可。 Linux x64 CPython 3.12.16 原生编译，30 项专项和 15 项既有点云/Poisson 回归通过。35,947 点 Bunny 扫描：分层设置 `cluster_size=10`、`maximum_variation=0.08`，保留 4,904 个唯一原始行；WLOP 设置 20%、8 次迭代并启用密度补偿，输出 7,189 个有限且互异的新坐标。双平台全量回归待执行。

## 保锐边双边点云平滑（已实现待验收）

`reconstruction.pointset_bilateral_smoothing` 绑定 CGAL 6.2.1 `bilateral_smooth_point_set`。使用已定向法线限制跨折边去噪，返回与输入逐行对应的点和更新后的单位法线；不修改输入、不估计朝向、不增删点。支持近邻数、优先查询半径、锐度角与迭代次数；稀疏球邻域沿用 CGAL 的近邻补充。不同于既有无须法线的 Jet 平滑，以及会移动并减少点数的 WLOP。CGAL [Point Set Processing 3](https://github.com/CGAL/cgal/tree/v6.2.1/Point_set_processing_3) 采用 GPL-3.0-or-later 或商业许可。 Linux x64 CPython 3.12.16 原生编译，21 项专项及 45 项既有回归通过。仓库 Oni 点云的 1,435 点在 18 邻居、22°、3 次迭代下全部保留，法线保持单位长度；专项直角样例中小锐度角抑制了跨边位移。双平台全量回归待执行。

## 保边点云上采样（已实现待验收）

`reconstruction.pointset_edge_aware_upsampling` 绑定 CGAL 6.2.1 `edge_aware_upsample_point_set`。输入坐标不动，新点追加在末尾，输出法线统一为单位向量；需要已定向法线，目标数包含原点。支持锐度角、折边敏感度及初始邻域。自动半径会按内部网格容量适当增大，显式半径导致网格过大时提前拒绝；原生未达目标、点坐标重合或返回非法法线时明确报错，不用重复点补数。该入口有别于不会新增点的双边平滑与减少点数的 WLOP。CGAL [Point Set Processing 3](https://github.com/CGAL/cgal/tree/v6.2.1/Point_set_processing_3) 采用 GPL-3.0-or-later 或商业许可。 Linux x64 CPython 3.12.16 原生编译，21 项专项及 66 项既有回归均通过。Oni 点云自动半径从 1,435 点增至 2,000 个互异点，原始坐标及行号不变，单位法线最大范数误差约 3.4e-16。双平台全量回归待执行。

## Jet 与 VCM 点云法线（已实现待验收）

在原有 `reconstruction.pointset_normal_estimation` 上增加 `method="jet"` 与 `method="vcm"`，PCA 默认路径不变。Jet 原生使用局部二次曲面拟合；VCM 绑定 Voronoi 协方差估计，公开偏移半径和可选卷积半径。输出先归一化再执行 CGAL MST；点和法线始终成对，可选择丢弃未定向点，不承诺原行序或全局朝外。CGAL [Point Set Processing 3](https://github.com/CGAL/cgal/tree/v6.2.1/Point_set_processing_3) 采用 GPL-3.0-or-later 或商业许可。 Linux x64 CPython 3.12.16 原生编译，18 项专项与 6 项既有法线回归均通过；覆盖平面、二次曲面、球面、参数和退化输入。Oni 1,435 点对照其文件附带法线，Jet/VCM 的无符号角差中位数为 8.41°/10.97°，P95 为 51.34°/73.69°；这是本样本的参考一致性，不是跨场景精度结论。双平台全量回归待执行。

## 点云平面区域增长（已实现待验收）

`shape_detection.detect_pointset_planes` 绑定 CGAL 6.2.1 [Shape Detection](https://github.com/CGAL/cgal/tree/v6.2.1/Shape_detection) 中的近邻区域增长和最小二乘平面拟合，输出原点行序标签和归一化平面方程；未分配为 -1。该模块使用 GPL-3.0-or-later 或商业许可。尚不包含 RANSAC 与非平面基元。Linux x64 CPython 3.12.16 原生编译，14 项专项通过；CGAL `building.xyz` 的 8,075 点得到 7 个平面、538 个未分配点，与上游同参数示例一致。另见[已有 Python 算法入口的包数](cgal-binding-package-count.md)。

## 批量几何谓词、最小包围和点集拟合（已实现待验收）

`geometry_primitives` 一批接入三个尚未单列的 CGAL 6.2.1 包：Kernel_23 的批量二维/三维方向与外接圆球内外判断（EPECK；浮点输入的精确判定）；Bounding_volumes 的最小包围圆、三维包围球和最小面积旋转矩形（二维精确构造再转 float64，三维浮点优化并复核半径）；Principal_component_analysis 的点集最小二乘直线和平面（输出质心、单位方向和质量，不承诺方向正负）。Bounding Volumes 与 PCA 采用 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16 原生编译，21 项专项通过；35,947 点 Bunny 的三维球复核无遗漏，二维投影可求包围矩形。全量双平台回归待执行。

## 二维 Minkowski 和、内接优化、锥图（已实现待双平台验收）

- [Minkowski_sum_2](https://github.com/CGAL/cgal/tree/v6.2.1/Minkowski_sum_2)：`planar_polygons.minkowski_sum` 原生精确约简卷积；支持凹外环、孔与任意输入绕序，沿用 NumPy 环。返回 float64，检查非有限或相邻点坍缩；不以直骨架偏移或凸包代替。圆弧的严格膨胀/侵蚀另待补。
- [Inscribed_areas](https://github.com/CGAL/cgal/tree/v6.2.1/Inscribed_areas)：`planar_optimization.get_maximum_inscribed_polygon` 以凸包为候选，返回 k 个原始点行号；面积精确、周长浮点。独立的 `get_largest_empty_rectangle` 返回给定矩形内避开点集的最大轴对齐矩形，用精确内核处理。
- [Cone_spanners_2](https://github.com/CGAL/cgal/tree/v6.2.1/Cone_spanners_2)：`spanners.get_cone_graph` 绑定原生 Theta、Yao 图，支持参数化锥数、方位及单双号扇区，返回无向边和欧氏权重；不公开 Boost 内部容器或渲染接口。
- 上述 CGAL 实现头为 GPL-3.0-or-later 或商业许可，不引入额外运行依赖。Windows/Linux 集中验收待执行。
- Linux x64 CPython 3.12.16 原生编译，新增 28 项与相关旧接口 29 项均通过。含凹多边形、孔保留与消失、穷举校验内接最优和最大空矩形、Theta/Yao 与直接搜索逐边对照。

## 三维定向包围盒、连续 Fréchet 距离、球面剖分（已实现待双平台验收）

- [Optimal_bounding_box](https://github.com/CGAL/cgal/tree/v6.2.1/Optimal_bounding_box)：`geometry_primitives.get_oriented_bounding_box` 对三维点使用 CGAL 的凸包加速和旋转优化，返回八角点，复检输入包含、正交性和角点连通关系。近似体积优化，不保证全局最优；拒绝共面及浮点落位失效。35,947 点 Bunny 输出体积约 0.002407，对照轴对齐盒约 0.002900；点包含复核通过。
- [Frechet_distance](https://github.com/CGAL/cgal/tree/v6.2.1/Frechet_distance)：`polylines.is_frechet_distance_larger` 与 `get_frechet_distance_interval` 提供二维、三维连续 Fréchet 阈值及指定误差区间，保留行进顺序；非离散距离，也不是最近边距离。精确端点与单点路径比较，限制精度不足的二分参数，返回区间计入舍入余量。高维距离和重复查询索引另待补。
- [Triangulation_on_sphere_2](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation_on_sphere_2)：`point_geometry.get_spherical_delaunay` 使用 CGAL 球面投影 traits 和 Delaunay，输出同输入行序的投影点与索引，分开返回用于拓扑闭合的补面，不当作真实区域。径向重复或过近触发明确错误。CGAL 自带 9,031 点 `poste_france.xyz`：18,058 实面、无补面，半径 100 最大投影偏差约 2.9e-14。
- 三组 CGAL 实现为 GPL-3.0-or-later 或商业许可。沿用现有依赖及 NumPy 输入；Windows/Linux 集中回归待执行。
- Linux x64 CPython 3.12.16 构建三组原生模块，新增 27 项和相关旧接口 52 项均通过；包括球面径向投影、开口球冠、近阈值精确端点、同顶点逆序折线、退化输入检查与旋转体积对照。

## 平面分区、线段扫描、像素舍入与视域（已实现待双平台验收）

- [Partition_2](https://github.com/CGAL/cgal/tree/v6.2.1/Partition_2)：`planar_polygons.partition_polygon` 提供 y 单调分区、两种近似凸分区及最少凸片分区。复核分区有效性，不引入新顶点，按原始行号返回逆时针片；区别于三角剖分。`planar_polygons.is_y_monotone_polygon` 单独绑定 CGAL 6.2.1 `is_y_monotone_2`（GPL-3.0-or-later 或商业许可，与现有 Partition_2 模块相同），待 Windows/Linux CPython 3.12 wheel 验收；用例覆盖凹环单调与非单调、异常环、两种绕序及分区片回归。
- [Surface_sweep_2](https://github.com/CGAL/cgal/tree/v6.2.1/Surface_sweep_2)：`planar_segments` 提供任意相交快速判定、事件点及相交切分。允许指定共享端点是否算相交、是否保留重叠子段重数。对 6.2.1 快速 visitor 漏掉的纯共端点事件用精确端点表补判。浮点输出不容许不同事件合并。
- [Snap_rounding_2](https://github.com/CGAL/cgal/tree/v6.2.1/Snap_rounding_2)：`planar_segments.snap_round_segments` 绑定普通与迭代像素舍入；每条原线段对应一条像素中心折线，即使落在单个像素也保留单点。输入仍为线段端点，不是逐点 round。200 条格线交叉实测 10,000 交点、20,200 切分线段、舍入保留 200 条源折线。
- [Visibility_2](https://github.com/CGAL/cgal/tree/v6.2.1/Visibility_2)：`planar_polygons.get_visibility_polygon` 使用三角展开，支持带孔凹多边形、内点及边界查询。输出正则闭域的逆时针外环，不返回零宽视线。共用精确面域校验；歧义边界点显式拒绝。安排结构是算法内部支撑，未新增通用排列 Python 接口。
- 四个包均采用 GPL-3.0-or-later 或商业许可，不添加新运行依赖。Windows/Linux 全量回归待执行。
- Linux x64 CPython 3.12.16：四组原生模块以及受影响的既有布尔、Minkowski 模块编译通过，37 项新增与 47 项相关回归全部通过。

## 周期剖分、网格裁剪、局部权重和凸包距离（已实现待双平台验收）

- [Periodic_2_triangulation_2](https://github.com/CGAL/cgal/tree/v6.2.1/Periodic_2_triangulation_2) 与 [Periodic_3_triangulation_3](https://github.com/CGAL/cgal/tree/v6.2.1/Periodic_3_triangulation_3)：`point_geometry.get_periodic_delaunay` 接收半开正方形/立方体内点，精确映射到单位格；输出每个唯一三角形/四面体的原点行号和各角周期整数偏移。可展开验证总体积、跨边面配对和单站点多周期副本。三维周期加权见后续扩充；二维加权原生模式未绑定。
- [PMP_Boolean_operations](https://github.com/CGAL/cgal/tree/v6.2.1/PMP_Boolean_operations)：现有包新增 `mesh_clipping.clip_mesh_plane`，支持两侧选择和实体封口；输入与浮点输出都复检几何，允许裁空，不把平面裁剪作为普通网格 split 或体布尔。CGAL `bunny00.off` 的 75,408 面裁至 38,409 面，Armadillo 的 52,000 面裁至 26,624 面，两组均复核保留侧正确。
- [Weights](https://github.com/CGAL/cgal/tree/v6.2.1/Weights)：`geometry_weights` 暴露二维/三维的批量余切、authalic、离散调和、均值、切线与 Wachspress 原始局部权重，以及三角面积、重心和混合 Voronoi 分配及均匀权重；不与现有插值坐标归一化或热法内部组装重复。
- [Polytope_distance_d](https://github.com/CGAL/cgal/tree/v6.2.1/Polytope_distance_d)：`geometry_primitives.get_convex_hull_distance` 绑定精确 QP 后端，返回任意维凸包平方距离、两侧见证点和支撑行号；包含退化凸包及交叠。不引入独立求解器接口。
- Weights 的所用实现为 LGPL-3.0-or-later 或商业许可；其余所用 CGAL 算法为 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16：五个原生模块构建，44 个新增及 44 个相关回归全部通过。Windows/Linux 集中全量验收待执行。

## 三维标量场等值面、局部曲面微分和脊线（已实现待双平台验收）

- [Isosurfacing_3](https://github.com/CGAL/cgal/tree/v6.2.1/Isosurfacing_3)：`isosurfacing.get_grid_isosurface` 接收三维 NumPy 标量场与原点、各轴间距，提供普通和拓扑正确 Marching Cubes，以及有限差分梯度的 Dual Contouring（三角面或四边形）。采样域截断不封边，不承诺任意输入流形；报错拒绝退化结果。当前不含八叉树及任意隐式回调，此接口不是输出四面体的 Mesh_3。
- [Jet_fitting_3](https://github.com/CGAL/cgal/tree/v6.2.1/Jet_fitting_3)：`surface_differentials.fit_surface_jet` 以首个样点为估计位置，用给定法向确定曲率正负，返回拟合位置、主方向和法向标架、二至四阶 Monge 系数与条件数。内部归一化尺度、拒绝共线与病态拟合，而非重复已有平滑或仅估计法向的入口。
- [Ridges_3](https://github.com/CGAL/cgal/tree/v6.2.1/Ridges_3)：`surface_ridges.get_surface_ridges` 从已计算的逐点曲率、主方向与导数追踪最大、最小或 crest 脊线，支持三/四阶判定，返回有序折线及原始边索引、插值权重。对歧义穿边提前报错，不以启发式线替代原生结果；脐点提取仍待补。
- 三组 CGAL 实现为 GPL-3.0-or-later 或商业许可。Linux 3.12 共 46 项专项通过；CGAL 64³ 标量图像在阈值 2.9 下，拓扑正确 Marching Cubes 输出 37,828 三角面，Dual Contouring 输出 18,914 四边形；解析脊线网格 255,360 面得到一条 641 点的 crest。Windows/Linux 全量回归待执行。

## 体网格四面体重划（已实现待双平台验收）

- [Tetrahedral_remeshing](https://github.com/CGAL/cgal/tree/v6.2.1/Tetrahedral_remeshing)：`tetrahedral_remeshing.remesh_tetrahedra` 对已存在的符合网格做等向重划，输入输出均为坐标、四面体、材料标签数组；默认冻结并逐面复核外边界和材料分界，允许显式开启边界重划。不替代从域构造网格，不充当任意输入的全局交叠检测器。`fixed_vertex_indices` 使用 [CGAL 6.2.1 原生顶点约束](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/include/CGAL/tetrahedral_remeshing.h#L138-L143) 固定选定输入点的坐标，输出仍重新编号；边界开启及关闭、内部非尖点和非法索引均有回归。新增原生空间尺寸回调、输入网格尺寸场、可写单元选区、显式面／边约束与可选约束折线光顺（6 模式，随 6.2.1 合包待验收）；输入仍为 NumPy 数组。已提供选择隔离、拓扑/材料保持、约束回归与无效参数用例，旧测试结论不作为这 6 个模式的验收证据。
- Linux x64 CPython 3.12.16：27 项专项通过。CGAL 官方 sphere.mesh 在冻结分界模式下由 3,586 增至 5,648 个四面体，外边界与体积保持；启用边界重划后边界为数值近似。所用实现为 GPL-3.0-or-later 或商业许可。

## 二维加性加权站点图（已实现待双平台验收）

- [Apollonius_graph_2](https://github.com/CGAL/cgal/tree/v6.2.1/Apollonius_graph_2)：`apollonius.ApolloniusGraph2` 接受带符号权重站点，返回可见和隐藏原始行号、无向邻接、按欧氏距离减权的最近站点；相同站点保留首次出现行号，等距由 CGAL 选择。与平方距离的 power 图不同，不新增通用剖分容器。
- Linux x64 CPython 3.12.16：15 项专项通过；CGAL 官方 500 站点数据中 492 可见、8 隐藏，5,000 查询与直接计算距离最小值一致。GPL-3.0-or-later 或商业许可。

## 从闭合曲面生成四面体网格（已实现待双平台验收）

- [Mesh_3](https://github.com/CGAL/cgal/tree/v6.2.1/Mesh_3)：`volume_meshing.tetrahedralize_closed_surface` 从单一外向三角壳网格创建体网格，含锐边保护、单元/面尺寸、表面逼近及顶点预算。返回正向四面体、域号、朝外边界和表面片号。预算触顶不返回半成品。当前不接多个壳体、内腔、多材料或可选 sliver 优化。新增可选 CGAL C3T3 原生转换特征导出（显式角点、子边），仍使用正则剖分；不调用原地重划 C3T3。6.2.1 合包验收待执行。GPL-3.0-or-later 或商业许可。
- Linux x64 CPython 3.12.16：20 项专项通过；实际 elephant.off（5,558 面）生成 10,688 个正向四面体、6,426 个朝外边界面。本批 6 个新增原生模块共 108 项新增测试、43 项相关回归通过。尚未进行扩充分支的 Windows/Linux 全量验收。

## 二维包络、线段站点、盒重叠及三维重心坐标（已实现待双平台验收）

- [Alpha_wrap_2](https://github.com/CGAL/cgal/tree/v6.2.1/Alpha_wrap_2)：`alpha_wrapping.alpha_wrap_2d` 支持二维点集、线段汤及三角面汤，返回带洞环组；可按种子保留指定空腔。CGAL 官方 circles 数据投影后 1,101 点均严格位于结果内；23 项专项通过。
- [Segment_Delaunay_graph_2](https://github.com/CGAL/cgal/tree/v6.2.1/Segment_Delaunay_graph_2)：`segment_delaunay.SegmentDelaunayGraph2` 提供混合点和线段的欧氏最近站点、有限邻接，以及原始行号来源表；重复、共享端点保留所有来源，未切分交叉或重叠明确拒绝。CGAL 官方 447 线段数据的 2,000 次查询与穷举最短距离完全一致；15 项专项通过。
- [Box_intersection_d](https://github.com/CGAL/cgal/tree/v6.2.1/Box_intersection_d)：`box_intersection.get_box_overlap_pairs` 支持 1～4 维单集合和双集合盒重叠，闭/半开边界可选，返回排序去重的原始下标。64,000 个格点立方体输出 789,516 个闭区间相触对，半开模式为零，均与解析值一致；27 项专项通过。
- [Barycentric_coordinates_3](https://github.com/CGAL/cgal/tree/v6.2.1/Barycentric_coordinates_3)：`barycentric_coordinates_3` 提供四面体的精确仿射权重（可求外部有符号权重），及闭合三角笼的均值、离散调和、Wachspress 权重。后两种需凸笼；笼外 NaN、边界由实际所在三角形精确求值，浮点病态明确拒绝。21 项专项通过；250 顶点、496 面球形凸笼的 1,000 个查询经三种方法复核仿射重构，最大误差约 1.55e-15。
- 上述 CGAL 实现为 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16 下 86 项新增与 49 项相关回归通过，Windows/Linux 集中全量回归待执行。

## 双曲剖分、分层点分区和空间排序（已实现待双平台验收）

- [Hyperbolic_triangulation_2](https://github.com/CGAL/cgal/tree/v6.2.1/Hyperbolic_triangulation_2)：`hyperbolic_triangulation.get_hyperbolic_delaunay` 使用精确圆内核，返回 Poincaré 单位圆盘的有限三角面与测地边、原始代表行号。无需 CORE 或 LEDA；检查单位圆严格内侧及重复点。10,000 点结果 19,470 面、29,469 边，复核所有面外接圆严格在域内。Linux 3.12 新增专项 18 项通过；GPL-3.0-or-later 或商业许可。
- [Orthtree](https://github.com/CGAL/cgal/tree/v6.2.1/Orthtree)：`point_orthtree.partition_points` 接收 Nx2/Nx3 点，按桶容量和深度返回自适应四叉树/八叉树的格子边界、父子和原始行到叶号。以精确有理中点分割，保留重复点和缺点空格；不重复空间最近邻。37,706 个 Bunny 点均由对应格子包含。Linux 3.12 新增 20 项通过；GPL-3.0-or-later 或商业许可。
- [Spatial_sorting](https://github.com/CGAL/cgal/tree/v6.2.1/Spatial_sorting)：`spatial_sorting.get_spatial_sort_order` 提供二维、三维 Hilbert 与多尺度排列，支持按中位点数或坐标中点分割。不更改坐标也不丢弃重复点。20 万三维点的 Hilbert 邻点平均距离从 0.662 降至 0.020（单位立方体）；Linux 3.12 新增 19 项通过。LGPL-3.0-or-later 或商业许可。

## 凸分解与加权球曲面（已实现待双平台验收）

- [Convex_decomposition_3](https://github.com/CGAL/cgal/tree/v6.2.1/Convex_decomposition_3)：`convex_decomposition.decompose_convex_pieces` 检查一致朝外的闭合单壳输入，用精确 Nef 集合分解并检查每块的支持平面与总体积；float64 结果复检拓扑和几何。604 面梳形解析网格分成 16 块、精确体积 75，独立分离轴验无内部重叠。15 项专项通过；不外露 Nef 通用容器。
- [Skin_surface_3](https://github.com/CGAL/cgal/tree/v6.2.1/Skin_surface_3)：`skin_surface.generate_skin_surface` 接收正平方半径的加权球及收缩因子，提供原生收缩、可选细分及收缩因子为 1 的球并集，输出闭合壳标签。官方 caffeine、molecule_tunnel 分别产出 24,632 面及 216,480 面，闭壳校验通过。26 项专项通过。
- 两组 CGAL 实现为 GPL-3.0-or-later 或商业许可。本批 Linux x64 CPython 3.12.16 共有 98 项新增测试与 69 项相关回归，Windows/Linux 全量验收待执行。

## 平面圆曲线交集和动态区间查询（已实现待双平台验收）

- [Circular_kernel_2](https://github.com/CGAL/cgal/tree/v6.2.1/Circular_kernel_2)：`circular_intersections` 直接提供圆/圆、无界直线/圆、圆弧/圆弧交集。区分相切、重合与多段重叠；交点精确确定后才转 float64，不允许不同点在舍入后合并。5,000 组随机圆对与解析检查一致；覆盖尺度 1e-200 到 1e200。22 项专项通过。
- [Interval_skip_list](https://github.com/CGAL/cgal/tree/v6.2.1/Interval_skip_list)：`interval_index.IntervalIndex` 提供一维批量点到区间包含查询，支持每一侧独立闭/开、重复区间，以及动态增删。CSR 命中为稳定编号，不做 epsilon 位移。60,000 个输入区间的 60,004 次查询得到 240,000 个命中，与解析结果一致；29 项专项通过。
- CGAL 实现皆为 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16：51 项新增、60 项相关回归通过；全量 Windows/Linux 验收待执行。

## 三维实体和、球面求交、采样与数值查询（已实现待双平台验收）

- [Minkowski_sum_3](https://github.com/CGAL/cgal/tree/v6.2.1/Minkowski_sum_3)：`solid_minkowski.get_minkowski_sum` 使用精确 Nef 计算两个闭壳固体的集合和，支持非凸，复查各轴极值和 float64 壳体。输出多壳或不可无退化转换时明确拒绝；非凸 L 形棱柱与盒的和体积为解析值 24。9 项专项。
- [Circular_kernel_3](https://github.com/CGAL/cgal/tree/v6.2.1/Circular_kernel_3)：`spherical_intersections` 提供球/球、平面/球、直线或闭线段/球、圆/球的原生精确分类与交集。区分相离、相切、交圆、重合；拒绝不同交点转 float64 后合并。6,000 组随机输入与解析检查一致；20 项专项。
- [Generator](https://github.com/CGAL/cgal/tree/v6.2.1/Generator)：`simplex_sampling` 直接使用原生三角形或四面体随机迭代器，按面积或体积有放回采样，返回原面/单元行号，支持每调用种子。Bunny 75,408 面生成 100,000 点，来源面最大偏差 6.76e-17；20 项专项。此项为 LGPL-3.0-or-later 或商业许可。
- [Constrained_triangulation_3](https://github.com/CGAL/cgal/tree/v6.2.1/Constrained_triangulation_3)：`get_constrained_tetrahedralization` 对单闭壳给出正向有限四面体及壳内外、约束子面来源，Steiner 点为 -1，不作 Mesh_3 质量细化。官方 cross.off 生成 225 四面体（152 壳内）及 130 可追溯约束面；13 项专项。
- [Point_set_2](https://github.com/CGAL/cgal/tree/v6.2.1/Point_set_2)：`PlanarPointSet` 支持动态插删与精确闭三角形／闭矩形范围查询；重合点在剖分内共享顶点，对外保留各自稳定编号。Bunny 投影 37,706 点的 60 次矩形查询吻合穷举；20 项专项。
- [Stream_lines_2](https://github.com/CGAL/cgal/tree/v6.2.1/Stream_lines_2)：`trace_streamlines` 以种子和规则二维向量场调用 CGAL RK 中点积分，给出折线和边界、静止、步数上限、近闭合等停因。不含自动布种与显示。官方 39×39 向量场得到 405,796 个有限域内点；9 项专项。
- 已计入的 [Shape_detection](https://github.com/CGAL/cgal/tree/v6.2.1/Shape_detection) 补 `shape_ransac.detect_pointset_shapes_ransac`：Efficient RANSAC 原生拟合平面、球、圆柱、圆锥及圆环面，返回原行标签和类型化模型。使用三维邻域聚类、可复现种子；不取代既有平面区域生长。官方 926 点球面全部归于同一球、半径 9.99962；24 项专项。
- 除另列 Generator 外采用 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16：115 项新增测试、86 项相关回归通过；Windows/Linux 全量验收仍待执行。

## 周期体网格、高维剖分与点到盒索引（已实现待双平台验收）

- [Periodic_3_mesh_3](https://github.com/CGAL/cgal/tree/v6.2.1/Periodic_3_mesh_3)：`generate_periodic_volume_mesh` 原生三线性周期场支持单位立方体内单相和双相，返回逐角整数偏移、正向四面体与定向界面标签。Schwarz P 的 24³ 网格生成 10,308 个四面体，总体积为 1；15 项专项。 新增长方体周期、原生域回调、多材料及采样尺寸场 4 项，待 Linux 合包验收；前述历史用例不构成新模式已验收。 已有原生复形细化、全局 Lloyd/ODT、局部 Perturb/Exude 另 3 项待合包验收；特征保护暂缓，优化不写回底图。
- [Triangulation](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation)：`get_delaunay_triangulation` 返回 4～8 维点的正向单纯形、互逆面邻接、定向凸包面与重复点首次行号。要求满秩，不替代已有低维剖分，不公开 C++ 容器。1,000 个四维点得 25,723 个正向单元，复核凸包边界；13 项专项。
- [SearchStructures](https://github.com/CGAL/cgal/tree/v6.2.1/SearchStructures)：`BoxIndex` 用分层线段树对固定的 2～4 维盒做重复点包含查询，支持闭/半开边界、稳定原行号与 CSR 结果。5,832 个三维盒的中心点和边角两批查询与解析计数一致；20 项专项。
- [Voronoi_diagram_2](https://github.com/CGAL/cgal/tree/v6.2.1/Voronoi_diagram_2)：`VoronoiDiagram2` 使用 CGAL 精确点站点适配器，返回有限交汇点、分段边、射线及直线，原始代表站点编号，并定位单面、边和顶点的全部精确等距代表。5,000 站点得到 9,981 交汇点、14,963 段和 17 射线，1,000 查询对照穷举；11 项专项。
- [Classification](https://github.com/CGAL/cgal/tree/v6.2.1/Classification)：`geometry_classification` 提供点云局部协方差谱特征和 ETHZ 监督分类，可重复查询模型并保留原类别编号，支持训练忽略行，无 OpenCV 或模型序列化。官方 b9 点云的单场景留出 610 个点全部正确，不代表跨场景准确率；24 项专项。
- [Optimal_transportation_reconstruction_2](https://github.com/CGAL/cgal/tree/v6.2.1/Optimal_transportation_reconstruction_2)：`reconstruct_pointset_2d` 从带权无序点生成开放/闭合边图与孤立点，允许坐标重定位并标记来源，用目标点数、折叠预算与 Wasserstein 容差终止，复核平面图。两个官方加权或带噪台阶样本各由 160 个点生成 49 个顶点；18 项专项。
- 所用 CGAL 实现为 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16：101 项新增测试与 103 项相关回归通过；Windows/Linux 全量验收仍待执行。

## 高维谓词、L∞ 线段站点和线段包络（已实现待双平台验收）

- [Kernel_d](https://github.com/CGAL/cgal/tree/v6.2.1/Kernel_d)：`kernel_d_predicates` 直接绑定精确有理动态维内核，提供 4～64 维仿射秩、单纯形方向和闭包含、外接球一侧及平方距离比较；与高维剖分独立。16 项专项含极大值、次正规数及分数计算对照；LGPL-3.0-or-later 或商业许可。
- [Segment_Delaunay_graph_Linf_2](https://github.com/CGAL/cgal/tree/v6.2.1/Segment_Delaunay_graph_Linf_2)：`SegmentDelaunayGraph2(..., metric="linf")` 返回按 Chebyshev 度量的线段／点最近站点和有限邻接，共用来源映射，默认欧氏行为不变。官方 447 段的 2,500 次查询与穷举一致；9 项新增和 15 项原欧氏回归通过。
- [Envelope_2](https://github.com/CGAL/cgal/tree/v6.2.1/Envelope_2)：`get_segment_envelope` 精确计算二维线段上下包络；分别返回实际断点值与开区间限制、跳变、孤立垂线与并列源行号。10 项新增，含随机区间穷举及精确交点、重合和间隙。
- 后两个包所用实现为 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16 已通过专项；Windows/Linux 全量验收待执行。

## 曲面环、面代理及几何约束（已实现待双平台验收）

- [Surface_mesh_topology](https://github.com/CGAL/cgal/tree/v6.2.1/Surface_mesh_topology)：`SurfaceCycleTopology` 对连通有向闭三角壳的原始边环判断能否收缩，或按单位边权求全局和指定起点的最短不可收缩环。不是连续测地线。球面返回无环，解析环面和官方双环面有独立验证；22 项专项。
- [Envelope_3](https://github.com/CGAL/cgal/tree/v6.2.1/Envelope_3)：`TriangleEnvelope3` 针对非垂直三角面计算 XY 投影的上下包络，可返回查询高度、所有并列来源及投影子域/洞和左右边邻接。CGAL 官方相交三角面的上下包络各 2,401 个查询吻合独立插值；14 项专项。
- [Surface_mesh_approximation](https://github.com/CGAL/cgal/tree/v6.2.1/Surface_mesh_approximation)：`approximate_surface_vsa` 对连通有向流形三角面进行 L2,1 代理聚类，返回原始面标签和代理法向。可选网格仅在上游成功且拓扑、几何有效性复核通过时返回；不承诺近似误差或体积。立方体 192 面近似为闭合 18 面；20 项专项。
- [Shape_regularization](https://github.com/CGAL/cgal/tree/v6.2.1/Shape_regularization)：对已检测三维平面做关系规则化，并提供有序二维开放、闭合轮廓规则化，二者都不需要 OSQP。三维正交选项需显式对称轴；未接任意无序线段 QP。官方轮廓 81 点规则化为 66 点，复核无交叉；34 项专项。
- 所用 CGAL 实现为 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16：90 项新增测试与 95 项相关回归通过；Windows/Linux 全量验收待执行。

## 曲面显式面位置最短路径（已实现待双平台验收）

- [Surface_mesh_shortest_path](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/include/CGAL/Surface_mesh_shortest_path/Surface_mesh_shortest_path.h#L2675-L2728)：`ExactGeodesicSolver.get_shortest_paths_from_face_locations` 绑定 CGAL 6.2.1 原生面与重心坐标路径查询；保留原始面行号、重心权重顺序和最近源位置，不投影到其他面。已有顶点与投影路径不变。新增原生顶点子集距离、连续面位置距离、有序单纯形、射线点定位、最近点定位（SUP-034 共用能力仅计一次）、稳定源增删，共 6 模式待 Linux 合包验收。CORE 精确平方根内核另列，EPICK 模式不冒称精确平方根。
- 测试：不对称重心权重及循环换序、跨边解析距离、相同坐标的断开面、多源序号、边和顶点、非法/退化输入及空批次，见 `tests/surface/test_geodesics_face_locations.py`。Windows/Linux x64 CPython 3.12 原生 wheel 回归待验收。CGAL 包为 GPL-3.0-or-later 或商业许可。

## 平面排列、单模可脱离、环谓词与原生内蕴热法（已实现待双平台验收）

- [Arrangement_on_surface_2](https://github.com/CGAL/cgal/tree/v6.2.1/Arrangement_on_surface_2)：`SegmentArrangement2` 原生精确线段排列，保留交叉、重叠、反向重复的全部源行号，返回有限顶点、完整半边及面环/孔，查询可定位点、边、面。81×81 网格的 6,400 有界面定位全部吻合；8 项专项。
- [Set_movable_separability_2](https://github.com/CGAL/cgal/tree/v6.2.1/Set_movable_separability_2)：`planar_mold_casting` 返回给定方向对应的出口边，以及每条边的顺时针闭可行角域，精确端点可追溯原边号。单模平移脱离，不是任意两物体的通用运动规划；18 项专项。
- [Polygon](https://github.com/CGAL/cgal/tree/v6.2.1/Polygon)：`polygon_queries` 直接返回普通二维环的简单性、凸性、精确有向面积和绕序，以及精确点侧分类。不为非简单环假定面积值；21 项专项。LGPL-3.0-or-later 或商业许可。
- [Heat_method_3](https://github.com/CGAL/cgal/tree/v6.2.1/Heat_method_3)：`get_intrinsic_heat_geodesic_distances` 用 CGAL 内蕴 Delaunay 剖分和一次复用的分解，对不同源单独求距离后逐点取最小。默认自有热法不改，不使用 CGAL 的多源合并后位势折叠策略。508 源凹起伏圆盘中，原始合并策略约 83.4% 违反测试下界，独立源最小值无此类违例，所有源精确为零。偏斜平面 43×41 网格同输入对照既有直接热法，平均相对误差由 35.45% 降至 1.35%（该样例，不泛推至所有网格）；13 项专项。 新增可复用的原生 Direct/IDT 热法对象，显式联合多源、原生源增删及可选局部共线面 mollify 共 5 模式，待 Linux 合包验收；不替代既有默认热法或独立源最小值。
- [Nef_2](https://github.com/CGAL/cgal/tree/v6.2.1/Nef_2)：`PlanarNefSet` 用精确有理扩展内核构造有界多边形和无界半平面，支持交、并、差、对称差、补、内部、闭包和边界；组合后保留孤立点与边，按真实成员查询而非正则化近似。10 项专项。
- 除 Polygon 外，以上所用 CGAL 实现为 GPL-3.0-or-later 或商业许可。Linux x64 CPython 3.12.16：70 项新增及 39 项相关回归通过；Windows/Linux 全量验收仍待执行。

## 三维 Nef 集合、代数实根与已有包增量（已实现待双平台验收）

- [Nef_3](https://github.com/CGAL/cgal/tree/v6.2.1/Nef_3)：`SpatialNefSet` 从精确二进有理半空间构造开放、封闭或无界三维集合，支持原生布尔、补、边界、闭包和内部，保持孤立面/边/点并查询所在分层。官方示例的立方体 343 个网格查询与解析预期一致；14 项专项。GPL-3.0-or-later 或商业许可。
- [Algebraic_kernel_d](https://github.com/CGAL/cgal/tree/v6.2.1/Algebraic_kernel_d)：`get_real_root_intervals` 用原生一元实根隔离，按输入 float64 的精确二进有理值计算根与真正重数；输出相邻 float64 保守区间，根不合并，不依赖 GMP/MPFI。支持度数至 256，22 项专项。LGPL-3.0-or-later 或商业许可。
- 已计入的 PMP_Remeshing 补 `smooth_mesh_angles` 原生仅角度平滑，保持顶点编号、面及边界、用户约束，不引入 Ceres；拒绝自交、反转或全局最小角退化。官方 bear 27,648 面最小角 21.73°→28.51°；17 项专项。
- 已计入的 Point_set_processing_3 补 `get_average_point_spacing` 及 `get_local_point_scales` 的二维/三维点集邻距与自适应尺度。CGAL 局部平方距离转原坐标单位半径；官方 21,000 点样本的 840 查询中邻数中位 70、半径中位约 0.09354；14 项专项。上述已计入包不增加覆盖分子。
- Linux x64 CPython 3.12.16：67 项新增与 61 项相关回归通过；Windows/Linux 全量验收待执行。

## 六面体拼合、隐式有序矩阵与有界多材料 Mesh_3（已实现待双平台验收）

- [Linear_cell_complex](https://github.com/CGAL/cgal/tree/v6.2.1/Linear_cell_complex)：`get_hexahedral_incidence` 直接构建、检查并拼合原生六面体胞腔，返回有向四边面、原始单元所有权与边界。拒绝非法共享面、不一致方向和多余非流形轨道；不是全局非邻单元相交检测。官方接口上验证 1,728 个单元的 5,616 个唯一面及 864 个边界面与解析计数吻合；15 项专项。LGPL-3.0-or-later 或商业许可。
- [Matrix_search](https://github.com/CGAL/cgal/tree/v6.2.1/Matrix_search)：`get_pair_sum_lower_bound` 原生排序矩阵搜索最小满足阈值的配对和及最早字典序见证。用各轴复制末值的虚拟方阵避免 6.2.1 长方阵填充行列交错，既不产生新值也不物化全矩阵。5 万×6 万的 30 亿个隐式候选返回精确和值 222,222，分数和枚举交叉验证；19 项专项。GPL-3.0-or-later 或商业许可。
- 已计入的 Mesh_3 补 `generate_labeled_volume_mesh` 多材料有界标量网格，以浮点体素内插生正向四面体和一致定向的材料界面。允许嵌套及断开相同材料区域，明确拒绝原生三相交汇标签不一致。32³ 的三材料样本生成 8,755 四面体，三个解析体积的绝对误差均小于 0.00111；20 项专项；不新增包计数。
- 已计入的 Minkowski_sum_2 增加 `rounded_offsets_2`：原生近似圆盘外扩（含洞）及简单环内缩，显式误差容限，不将真实直线段/圆弧离散成折线。两个官方内缩样例及一外扩样例采样校验；14 项专项。精确 conic 路径仍依赖未接入的 CORE/LEDA，不冒充精确偏置。
- 已计入的 Periodic_3_triangulation_3 增加 `get_periodic_regular_triangulation`：三维加权周期剖分返回四面体、逐角整数偏移、重复/外显关系与隐藏点标记；依 CGAL 限制权重为 0≤w<P²/64。75 加权站点样例得到 475 四面体、3 隐藏点，复查缝合、体积及最小周期幂距离。18 项专项。
- Linux x64 CPython 3.12.16：86 项新增与 100 项相关回归通过；Windows/Linux 全量验收待执行。

## 扩充分支集中验收准备

- 已计入的 PMP_Mesh_repair 新增 `get_mesh_boundary_loops` 和 `fill_mesh_hole`，按原始索引指定一条环，单独三角化或细化，保持其他孔及输入数组前缀；复核缝合、原始边、连通圆盘和自交。官方鲨鱼网格的四个孔逐次独立填补，其余三个每次保持；18 项专项。
- 已计入的 Surface_mesh_parameterization 为 `parameterize_disk` 增加原生 ARAP 自由边界模式，不替代原有五种默认/选项，也不是三维形变。切缝圆柱两侧保持独立编号，最大边长相对误差约 0.016%；新增 4 项、原 7 项复测通过。
- 已计入的 Arrangement_on_surface_2 补 `CircularArrangement2`，直接保存混合线段和通过三点定义的有向圆弧排列、半边拓扑和原始来源；无采样近似，整圆可由两段表达。500 条输入的压力样本验证拓扑、定位和半边关系；9 项专项。
- 加入 [未单列包及集中验收账](cgal-expansion-acceptance.md)，包级分子不变。PR build 保证 Windows/Linux x64 CPython 3.12、有限并行、同架构 wheel 隔离安装后全量回归；不公开 PR 的二进制 wheel。

## 直接数值与拓扑能力补充

- [Modular_arithmetic](https://github.com/CGAL/cgal/tree/v6.2.1/Modular_arithmetic)：`get_lattice_simplex_volumes` 用 CGAL 模剩余和 CRT 计算 int64 三角形/四面体精确有向归一化体积；输出原生 Python 大整数避免 int64 溢出。50,000 个大范围四面体测试约 0.33 秒，随机值与直接整数行列式吻合；7 项专项。LGPL3+ 或商业许可。
- [QP_solver](https://github.com/CGAL/cgal/tree/v6.2.1/QP_solver)：`project_points_to_halfspaces` 直接用 CGAL 精确二次规划将 2D/3D 点投影到闭半空间的交集，返回欧氏距离及活跃约束见证，原生验证最优或无解。无界与低维可用，不暴露通用求解器；19 项专项。GPL3+ 或商业许可。
- [Surface_mesh](https://github.com/CGAL/cgal/tree/v6.2.1/Surface_mesh)：`get_polygon_mesh_connectivity` 用原生半边导航，输出混合 n 边形、三角形的有向拓扑与原始行号。不三角化、不焊接、不暴露可变通用容器。117,600 混合面得到 393,120 有向半边并核对边界；33 项专项。GPL3+ 或商业许可。
- [BGL](https://github.com/CGAL/cgal/tree/v6.2.1/BGL)：`cut_mesh_seams` 原生 Seam_mesh 依原边切缝，返回新增顶点来源及切缝两侧边界。闭合环面以 192 原边切开后可按数值契约重导入，圆柱切缝后通过 ARAP；16 项专项。LGPL3+ 或商业许可。
- [Polynomial](https://github.com/CGAL/cgal/tree/v6.2.1/Polynomial)：`get_polynomial_gcd` 与 `square_free_decompose` 支持精确一元多项式首一 GCD、无平方因子分组及重数；支持无损整数及输入二进有理浮点，输出精确 Fraction，重构复核，不重复实根隔离。15 项专项。LGPL3+ 或商业许可。
- Linux x64 CPython 3.12.16：90 项新增与 67 项相关回归通过。本批单独保留扩充支线，不覆盖仍在运行的验收候选。

## 精确平面键、认证距离与阈值连通

- [Algebraic_foundations](https://github.com/CGAL/cgal/tree/v6.2.1/Algebraic_foundations)：`get_hyperplane_keys` 使用 CGAL 分数分解与整数 GCD/整除，输出 2D 线/3D 平面的精确本原整数系数；可保留原朝向，不使用单位化或 epsilon 去重。12 项专项，覆盖超过 2,000 位的系数及尺度不变量。LGPL3+ 或商业许可。
- [Miscellany](https://github.com/CGAL/cgal/tree/v6.2.1/Miscellany)：`get_edge_threshold_components` 仅在给定原始边上按精确欧氏长度阈值合并，原生 Union_find 一次累积处理多半径，返回稳定原始代表行号与大小；不隐式生成最近邻图。16 项专项；4 万点格的解析计数一致。LGPL3+ 或商业许可。
- [Number_types](https://github.com/CGAL/cgal/tree/v6.2.1/Number_types)：`point_distance_bounds` 用 CGAL MP_Float 和向外区间算点对欧氏距离认证区间，以精确运算确认邻接 float64 端点，浮点位相邻及溢出均定义；精确半径比较不把舍入相等当作真实相等。18 项专项，3,190+ 条独立有理 oracle 检查。LGPL3+ 或商业许可。
- Linux x64 CPython 3.12.16：46 项新增及 41 项相关回归通过；以上不改变正在运行的双平台验收候选。

## 抽象曲面的定向边粘接

- [Combinatorial_map](https://github.com/CGAL/cgal/tree/v6.2.1/Combinatorial_map)：`analyze_polygon_edge_gluings` 从显式反向边配对构造原生二维图，输出顶点、边、面轨道、边界环、连通分量及 Euler/亏格。严格核对局部顶点链、边界和可定向流形，不依赖坐标焊接。不支持同向扭转，不暴露原生容器。4,200 四边形磁盘/环面和 250 随机真值映射均通过；LGPL-3.0-or-later 或商业许可。
- Linux x64 CPython 3.12.16：21 项专项与 55 项相关回归通过。未改动正在执行的 PR #2 验收头。

## 扭转粘接、指定内边翻转与多面拓扑

- [Generalized_map](https://github.com/CGAL/cgal/tree/v6.2.1/Generalized_map)：`analyze_generalized_polygon_gluings` 原生二维 GMap 用同向或反向配对，验证顶点链、边界和可定向性，输出 Euler、亏格／交叉帽数。莫比乌斯带、克莱因瓶、射影平面与 400 个随机映射的独立 oracle 一致；20 项专项。LGPL3+ 或商业许可。
- [TDS_2](https://github.com/CGAL/cgal/tree/v6.2.1/TDS_2)：`flip_planar_triangulation_edge` 在经过验证的平面三角磁盘上对指定合法内边调用原生翻转。原点和其他面行不变，返回更新的两面及顶点对侧邻接；不重新 Delaunay 化。114,242 面测试仅改两行，外边界保持；23 项专项。GPL3+ 或商业许可。
- [TDS_3](https://github.com/CGAL/cgal/tree/v6.2.1/TDS_3)：`get_tetrahedral_incidence` 对已有 tetra 数组构造原生关系，返回有向面、对侧邻居与有序边环或开放边扇。并非 Mesh_3 或重划，不全局检测未相邻单元交叠。48,000 单元产生 98,400 面，边界与解析公式核实；18 项专项。GPL3+ 或商业许可。
- [Polyhedron](https://github.com/CGAL/cgal/tree/v6.2.1/Polyhedron)：`split_polyhedral_facet` 在有向流形面上沿指定非邻原点对拆分严格凸共面的单面；验证方向、切口和原行号，其他面及点不变，不全局重构；9 项专项。GPL3+ 或商业许可。
- GLPK 多边形重建与两个 Kinetic 包不随当前候选交付；独立实验、试验构建和原生提案均不计入 112 个默认绑定。
- 默认功能 Linux x64 CPython 3.12.16：70 项新增和 96 项相关回归通过；独立扩充分支不覆盖 PR #2 的验收候选。

## 共面拓扑合并及多材料四面体界面

- [HalfedgeDS](https://github.com/CGAL/cgal/tree/v6.2.1/HalfedgeDS)：`join_coplanar_faces` 用原生 HalfedgeDS 装饰器消除指定共享边；验证有向流形、精确共面和简单合并轮廓，保留全部点、其他面与来源编号。26 项专项；51,200 面规模验证。LGPL3+ 或商业许可。
- [SMDS_3](https://github.com/CGAL/cgal/tree/v6.2.1/SMDS_3)：`get_material_interfaces` 在既有体网格上提取原生 C3T3 材料内外界面、有向两侧单元与多材料交汇边，可筛选一个材料。没有全局排查不相邻单元重叠，也不重新划分。21 项专项；48,000 单元规模验证。GPL3+ 或商业许可。
- Linux x64 CPython 3.12.16：47 项新增及 41 项相关回归通过；Windows/Linux 全套 wheel 验收尚未执行到该扩充提交。

## 闭合双曲曲面与高维最远点剖分

- [Periodic_4_hyperbolic_triangulation_2](https://github.com/CGAL/cgal/tree/v6.2.1/Periodic_4_hyperbolic_triangulation_2)：`get_bolza_delaunay` 在固定 Bolza 八边形的闭合属二曲面上计算原生周期 Delaunay。返回双向面配对、周期提升图幅和用户／辅助点来源。严格检查域内点、Euler 特征数与缝两侧双曲距离；不是单位圆内的普通剖分。仅此目标启用 CGAL 自带 CORE（LGPL3+），不增加 GMP/MPFR/LEDA；本包 GPL3+ 或商业许可。
- [Triangulation](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation)：`get_furthest_delaunay_triangulation` 用现代 Epeck_d 精确抬升，取上壳并投影得到 4–8 维最远点 Delaunay。保留 int64 全宽度，对照精确球约束与体积，区别于现有最近点 API。弃用的 Convex_hull_d 不计入。
- [Triangulation_on_hyperbolic_surface_2](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation_on_hyperbolic_surface_2)：`generate_genus2_hyperbolic_domain` 和 `triangulate_genus2_hyperbolic_domain` 直接用原生有理核构造并翻边。接受满足精确面积 4π、严格凸和对边粘合的自定义基本域；比较局部图幅的跨缝边长，逐角验证商曲面为单顶点、九边、六面。不是固定 Bolza 或普通圆盘剖分，不依赖 CORE/GMP/MPFR。GPL3+ 或商业许可。
- Linux x64 CPython 3.12.16：41 项新测试及 31 项关联回归通过；闭合双曲度量接口使用分别验证的默认构建目标。Windows 尚未验收。

## 精确凸球面求交

- [Nef_S2](https://github.com/CGAL/cgal/tree/v6.2.1/Nef_S2)：`intersect_convex_spherical_polygons` 只接受同一开放上半球中的两个闭合严格凸轮廓，用一次原生 Nef 求交并以独立的齐次整数半空间约束验证实际标注球图与边界。仅接触或验证不符时拒绝，不支持任意布尔链、XOR 或孤点。此前观察到的原生广义布尔错误未修复，不能将此范围扩大到任意球面 Nef。GPL3+ 或商业许可。
- Linux x64 CPython 3.12.16：17 项新测试和 28 项相关回归通过；另有 250 对严格凸轮廓与独立分数交集逐项一致。Windows 尚未验收。

## 已发现的全量回归问题

- [94 包候选的 Linux wheel 回归](https://github.com/SindreYang/sindre_cgal/actions/runs/48464999654/job/148874784080)完成构建及安装，1,576 通过、4 失败。四项共用的圆锥／平盘样例中，扇面和第一环的一侧沿共享边采用相同方向，原生 Surface_mesh 正确拒绝。复现旧样例的四项失败后仅纠正环面的绕向，不修改网格点、三角形集合、断言阈值或测地线实现；Linux 3.12 的 61 项精确／解析及内禀热法专项通过。新的完整构建与回归不能沿用旧提交的状态。

### 带来源映射的非流形三角面集合拆分（新增待验）

- 固定 CGAL 6.2.1 [`duplicate_non_manifold_edges_in_polygon_soup`](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/orient_polygon_soup_extension.h#L60-L83)，GPL-3.0-or-later 或商业许可。
- `sindre_cgal.repair.detach_nonmanifold_triangle_soup(vertices, faces)` 返回 `out_vertices, out_faces, source_vertex`。保留所有面、绕序及输入顶点；可用 `source_vertex` 传递原始逐点属性。同方向的两面共边也可能拆分；不自动定向、焊接、补洞或修复自交。
- [专项测试](../tests/mesh/test_soup_detachment.py)覆盖保序映射、孤立及同坐标点、同向共边、共享点、多面共边、空面和非法数据；正式 wheel 跨平台回归以本 PR 的 CI 为证，未完成前不标验收。

## 三角网格平面区域生长（实现待验收）

`shape_detection.detect_mesh_planes` 直接使用 CGAL 6.2.1 `One_ring_neighbor_query`、`Least_squares_plane_fit_region` 和拟合种子排序。保留输入面行号、不将仅共享顶点或同平面但断开的三角面合并。不修改点集 RANSAC 或点云区域生长。不重拟合的首面模型、任意多边形、面面积排序和区域边图不是此入口的一部分。

测试包括官方 `cube-sd.off` 三角化后逐面组验证、开口和断开区域、非法面、不可用坐标尺度及空结果。Windows/Linux CPython 3.12 原生 wheel 待验。该模块继续适用 Shape_detection 的 GPL-3.0-or-later 或商业许可。

### 三维共面点的单层凸包

`sindre_cgal.point_geometry.coplanar_hull_indices(points)` 在三维坐标中用 CGAL 6.2.1 原生凸包产生单层开口三角面。输入必须精确共面且不共线，结果索引指向原始行，重复坐标留首行；不承诺法线绝对朝向、不封口。既有 `convex_hull_indices` 的三维闭合体积合同不变。CGAL Convex Hull 3 GPL-3.0-or-later 或商业许可已在本库凸包功能中使用。生产轮包待验。

## 点集 Poisson 消除

`reconstruction.get_pointset_poisson_indices` 调用 [CGAL 6.2.1 Poisson 消除](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/poisson_eliminate.h#L221-L279)，按固定数量选择已有坐标，不移动或重新生成点；区别于网格/分层降采样及 WLOP。普通模式按输入行序返回，渐进模式保留原生输出顺序。原生函数在 [6.2.1 返回坐标](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/poisson_eliminate.h#L452-L455)，通过检查输入互异及输出精确匹配来恢复原行号。零体积或不能安全计算默认半径的包围盒必须指定正半径，不自动切换算法。仅公开 2D 表面/3D 体域及半径；不绑定内部权重截断、平铺或自定义函数。[专项](../tests/points/test_reconstruction_pointset_poisson_elimination.py)覆盖子集、参数及显式半径平面分布；Linux CPython 3.12 原生扩展已通过 25 项专项，双平台轮包验收待执行。

### 平面细化与共面裁剪

- `mesh_clipping.refine_mesh_plane` 调用 [CGAL 平面细化](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/refine_with_plane.h#L168-L217)，对无自交流形三角网格保留两侧及共用交线，不裁空、不封口，不返回原生边标签。
- `mesh_clipping.clip_mesh_plane(..., keep_coplanar=False)` 通过官方 [`use_compact_clipper`](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L975-L988) 排除共面面片，默认保留，不能与 `cap=True` 同时关闭。测试重放上游共面三角形用例，并比较细化前后两种裁剪侧的保留面积。

### 封闭壳体体域判定

- `repair.has_volume_boundary` 原生判断现有闭合壳体是否围成 CGAL 体域，不改变绕序或输入；合法绕序不兼容返回 `False`，无界体域仍可有效。
- 覆盖嵌套、多壳、倒向壳、交叉、退化、孤立点和非法索引；当前组合提交以独立轮包回归为准。


## 三维网格多结果布尔（已实现待验收）

- CGAL 6.2.1 `corefine_and_compute_boolean_operations`：`booleans.boolean_mesh_mesh_multi` 在一次共细化中计算请求的并、交及双向差。未请求的键不存在，原生流形计算失败为 `None`，成功空结果为两份空数组。复用现有同输入 C++ 对照，新增共面嵌套立方体对照；Windows/Linux CPython 3.12 待验收。
