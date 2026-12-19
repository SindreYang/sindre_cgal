# 空间查询、Voronoi 与插值去重核对（CGAL 6.2.1）

对照 `3010e0cbfb249041fa1f56afc0fc5cdc955b89d5` 的 53 个源码文件和相应上游手册。AABB 已在前批核对，本次不去重计数两遍。这里只记录已有与候选差异，没有新增绑定、命名承诺或回归结果。

| 官方包 | 已有或重叠 | 去重结论 |
|---|---|---|
| [Segment_Delaunay_graph_2](https://doc.cgal.org/latest/Segment_Delaunay_graph_2/) | 已有 `segment_delaunay.SegmentDelaunayGraph2` 的点、线段欧氏最近站点及有限邻接，继承全部共享端点和重复站点的来源。 | 拒绝未切分交叉和重叠；不输出无限对偶边或线段站点的对偶曲线。 |
| [Segment_Delaunay_graph_Linf_2](https://doc.cgal.org/latest/Segment_Delaunay_graph_Linf_2/) | `SegmentDelaunayGraph2(..., metric="linf")` 已调用原生 L∞ 图。 | 默认欧氏不变；共用来源和邻接合同，不以欧氏最近或普通点 KNN 替代。 |
| [Apollonius_graph_2](https://doc.cgal.org/latest/Apollonius_graph_2/) | 已接入 `apollonius.ApolloniusGraph2` 的加性有权最近站点、可见/隐藏站点与邻接。 | 加性欧氏距离减权重，与基于平方距离减权重的 power 图独立。 |
| [Voronoi_diagram_2](https://doc.cgal.org/latest/Voronoi_diagram_2/) | 已有 `VoronoiDiagram2` 的平面点站点、交汇点、线段、射线和直线。 | 保留关联站点及等距定位，不公开通用适配器内部；裁剪及加权站点暂未外露。 |
| [Point_set_2](https://doc.cgal.org/latest/Point_set_2/) | 已有 `planar_point_set.PlanarPointSet`，可插删并返回闭三角形或闭矩形内原点行号；重合点共享几何点，编号独立。 | 不重复现有 KNN 或圆范围查询。 |
| [Interval_skip_list](https://doc.cgal.org/latest/Interval_skip_list/) | 已有 `interval_index.IntervalIndex` 一维区间包含查询和增量插删。 | 各端点分别开闭，CSR 返回稳定区间编号；不复制 d 维盒配对。 |
| [Spatial_searching](https://doc.cgal.org/latest/Spatial_searching/) | 平均间距、PCA 法线等内部使用邻域，但无面向点坐标的可复用 KNN。AABB 解决的是连续线段或三角面，不是点样本。 | 统一点查询，区分最近/最远、精确/近似及范围，返回原点号与定义清楚的距离；只按可验证的模式扩充。 |
| [SearchStructures](https://doc.cgal.org/latest/SearchStructures/) | 已有 `box_index.BoxIndex`，可对同批 2～4 维盒反复查询包含点的盒原编号。 | 闭/半开边界, CSR 返回；不重复批量盒对或点 KD。 |
| [Box_intersection_d](https://doc.cgal.org/latest/Box_intersection_d/) | 已有 `box_intersection.get_box_overlap_pairs` 的单集合和双集合轴对齐盒重叠对，不与网格相交混用。 | 1 至 4 维，闭或半开，返回稳定去重的原始行号；任意维未公开。 |
| [Orthtree](https://doc.cgal.org/latest/Orthtree/) | 已有 `point_orthtree.partition_points` 的二维及三维点分区，保留原始行到叶的映射。 | 输出分区父子及边界；不重复最近邻、点云降采样，暂未暴露 grade 和邻接策略。 |
| [Spatial_sorting](https://doc.cgal.org/latest/Spatial_sorting/) | 已有 `spatial_sorting.get_spatial_sort_order` 的二维/三维 Hilbert 和多尺度排序。 | 中位数或坐标中点，返回原始索引；不新增排序 traits、数据对象或显示。 |
| [Interpolation](https://doc.cgal.org/latest/Interpolation/) | 无散点自然邻居/插值；现有等值线依赖已提供的逐点标量。 | 自然/规则邻居权重与值插值共享数据转换；需保留权重及原索引、定义凸包外结果，表面版本单独验证前置条件。 |
| [Barycentric_coordinates_2](https://doc.cgal.org/latest/Barycentric_coordinates_2/) | 精确测地线内部处理面内坐标，但未公开平面多边形坐标。 | 线段、三角形及简单多边形的广义坐标，方法用选项；与无固定边界的散点插值区别。验权重总和、仿射重构、落边。 |
| [Barycentric_coordinates_3](https://doc.cgal.org/latest/Barycentric_coordinates_3/) | 已有 `barycentric_coordinates_3` 的精确四面体及闭合三角笼广义坐标。 | 三角笼支持均值、离散调和、Wachspress，后两者须凸；越域返回 NaN，边界按所在三角面求值。 |

## 共享合同

- [三角面 AABB](../src/native/spatial/aabb.cpp)、[折线投影](../src/native/planar/polylines.cpp)、[面定位](../src/native/surface/geodesics_exact.cpp) 均查询连续几何；空间点索引才返回离散样本，验收用“落在边中点但不等于任一顶点”的样例区分。
- Voronoi 只建设一组站点/单元结果，点、线段、圆盘与度量由算法选择区分，不能把不同度量隐藏成同一数值合同。
- 邻居、插值和重心权重均返回 NumPy 数组或现有索引表示；分区和带孔/无限拓扑允许辅助索引数组，不暴露 CGAL traits。点查询支持并列距离及空结果的确定性。按领域复用窄范围基准，核对完再集中跑 Windows/Linux x64、Python 3.12。
