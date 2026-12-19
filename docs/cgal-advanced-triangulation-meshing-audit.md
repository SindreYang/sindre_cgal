# 高维与受限剖分、体网格去重核对（CGAL 6.2.1）

基准 `05a82239d207c56560b6004cd2f46a5e6f314525` 的 53 个源文件；下表对照官方手册与现有 C++ 调用。本轮新核对 21 个包；已核过的 Triangulation_2、Triangulation_3、Mesh_2、Alpha_wrap_3 不重复计数。候选不代表已实现或回归。

| 包 | 已有或重叠 | 差异与去重决定 |
|---|---|---|
| [Convex_hull_d](https://doc.cgal.org/latest/Convex_hull_d/index.html) | 高维凸包旧包无调用。 | 上游已弃用；高维凸包面从当前 dD 剖分外边界取得，单独验证极点/低秩，不再加旧后端。 |
| [TDS_2](https://doc.cgal.org/latest/TDS_2/index.html) | 2D Delaunay/CDT 内部已使用 TDS 及顶点/面信息。 | 不另暴露 TDS 构造/修改；剖分邻接是剖分接口可选索引结果。 |
| [Triangulation_on_sphere_2](https://doc.cgal.org/latest/Triangulation_on_sphere_2/index.html) | 二维平面 CDT 不保证球面三角化。 | 球心半径与球面点→球面索引面；近重复输入与有效球面约束单独验证。 |
| [Periodic_2_triangulation_2](https://doc.cgal.org/latest/Periodic_2_triangulation_2/index.html) | 普通二维剖分不处理跨边界周期邻接。 | 二维周期盒的单纯形及每角整数周期偏移，避免把同一站点复制当作新点。 |
| [Hyperbolic_triangulation_2](https://doc.cgal.org/latest/Hyperbolic_triangulation_2/index.html) | 已有 `hyperbolic_triangulation.get_hyperbolic_delaunay`；Poincaré 单位圆盘严格内域。 | 返回双曲三角面、边及原始行号，不以欧氏剖分代替；双曲 Voronoi 未公开。 |
| [Triangulation_on_hyperbolic_surface_2](https://doc.cgal.org/latest/Triangulation_on_hyperbolic_surface_2/index.html) | 无用户给定基本域的双曲曲面翻边/提升。 | 输入基本域或已有剖分及边配对，输出 Delaunay 化与有限提升；和曲面路径同伦是分开的操作。  当前锁定依赖不含原生头强制要求的 CORE／LEDA，不能沿用已绑定的双曲圆盘精确圆内核替代。 |
| [Periodic_4_hyperbolic_triangulation_2](https://doc.cgal.org/latest/Periodic_4_hyperbolic_triangulation_2/index.html) | 无 Bolza 曲面的周期双曲剖分。 | 与通用双曲曲面共用域数据及返回结构，只保留 Bolza 特有的插入/周期语义，不重复公开普通翻边。  当前锁定依赖不含原生头强制要求的 CORE／LEDA，不能沿用已绑定的双曲圆盘精确圆内核替代。 |
| [TDS_3](https://doc.cgal.org/latest/TDS_3/index.html) | 无 3D TDS 直接调用。 | 内部承载四面体，不导出通用 C++ 容器；索引邻接按用户查询需要纳入剖分。 |
| [Constrained_triangulation_3](https://doc.cgal.org/latest/Constrained_triangulation_3/index.html) | 已有单闭壳 `get_constrained_tetrahedralization`，保留壳内外掩码、约束子面及 Steiner 点来源。 | 不重复质量导向 Mesh_3；暂不公开内部/开放约束或多壳。 |
| [Periodic_3_triangulation_3](https://doc.cgal.org/latest/Periodic_3_triangulation_3/index.html) | 已有 3D 周期 Delaunay 与 regular。 | 均保留逐角整数偏移；加权接口保留隐藏和重复点来源，权重严格按原生周期上界限制。 |
| [Triangulation](https://doc.cgal.org/latest/Triangulation/index.html) | 已有 `high_dimensional_geometry.get_delaunay_triangulation` 的 4～8 维无权剖分、凸包面及邻接。 | 不替换 2D/3D API；高维 regular 等策略暂未接。 |
| [Alpha_shapes_2](https://doc.cgal.org/latest/Alpha_shapes_2/index.html) | 2D Delaunay 已有，未见 Alpha 分类。 | 补固定 α 的点/边/面分类、边界及阈值变化；共用剖分数据，不把凸包或外包络计入。 |
| [Alpha_shapes_3](https://doc.cgal.org/latest/Alpha_shapes_3/index.html) | 已有 3D Alpha Wrap，不是 3D Alpha Shapes。 | 后者从输入点单纯形分类，可有奇异面/边；支持普通与正则模式、阈值，测试须区分外包络。 |
| [Alpha_wrap_2](https://doc.cgal.org/latest/Alpha_wrap_2/group__PkgAlphaWrap2Ref.html) | 已有 `alpha_wrapping.alpha_wrap_2d`，可包围点集、线段汤或填充三角面汤。 | 返回外环及洞环；可传空腔内种子以保留指定洞，不把二维凸包作为替代。 |
| [Surface_mesher](https://doc.cgal.org/latest/Surface_mesher/index.html) | 没有旧 Surface_mesher 的隐式域接口。 | 上游已弃用；数值的仅表面网格生成归 Mesh_3 或相应等值面接口，不新增旧后端。 |
| [Skin_surface_3](https://doc.cgal.org/latest/Skin_surface_3/index.html) | 已有 `skin_surface.generate_skin_surface` 从加权球和收缩生成曲面。 | 支持原生球并集极限、细分和连通壳标签；不以 Poisson、等值面或 Alpha Wrap 替代。 |
| [SMDS_3](https://doc.cgal.org/latest/SMDS_3/index.html) | 无 3D 复形容器的对外接口。 | Mesh_3 内部使用，外部保留有限四面体、域号及表面片/特征索引，不单独公开容器。 |
| [Mesh_3](https://doc.cgal.org/latest/Mesh_3/index.html) | 已接入 `volume_meshing.tetrahedralize_closed_surface`，从一层闭壳生成带域标签及边界片的正向四面体。 | 另有有界标量网格的多材料域 API，支持无三相交汇的闭合材料界面；不重复纯表面模式。直接图像对象、坐标回调和可选 sliver 优化未暴露。 |
| [Isosurfacing_3](https://doc.cgal.org/latest/Isosurfacing_3/index.html) | 现已提供规则格点标量场等值面；与三角面上的一维 isolines 不同。 | 已接入 Marching Cubes/拓扑正确变体、Dual Contouring；保留八叉树和其他域类型差异。 |
| [Tetrahedral_remeshing](https://doc.cgal.org/latest/Tetrahedral_remeshing/index.html) | 已接入 `tetrahedral_remeshing.remesh_tetrahedra`，区别于曲面重网格和从域生成四面体。 | 常量目标边长、材料标签与可选边界细化；局部尺寸场、显式特征映射暂未外露。 |
| [Periodic_3_mesh_3](https://doc.cgal.org/latest/Periodic_3_mesh_3/index.html) | 已有 `generate_periodic_volume_mesh` 的周期标量场体网格。 | 表/体标签与逐角整数周期偏移，不与只剖分输入站点的周期 Delaunay 混为一谈。 |

## 执行顺序与验收边界

- 按基础数组合同、剖分与周期索引、约束域、网格生成及重网格的依赖顺序。普通四面体剖分、带边界约束的剖分、带材料与质量条件的体网格不可互相代验。
- 对照 [已有二维剖分](../src/native/triangulation/triangulation.cpp)、[已有 3D Alpha Wrap](../src/native/mesh/alpha_wrap.cpp) 与 [曲面等值线](../src/native/surface/isolines.cpp)。Alpha Shapes 保留输入点构成的单纯形语义，Wrap 是外包络，等值面取标量场水平集；三者不重做同一输出。
- TDS 与 SMDS 是实现层，不新增容器；废弃入口由现行算法承载，不重复绑定。符号域、周期格和一般体网格都保持坐标/索引输入，不增加文件读写、显示或通用 C++ 类型。
- 本轮仅改盘点文档。待全部核清再逐项补，最后 Windows/Linux Python 3.12 集中回归。
