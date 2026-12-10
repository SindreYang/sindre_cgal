# 曲面网格算法去重核对（CGAL 6.2.1）

对照版本：`d4353913fb806dfc76617fbd1a56c138b58d884e` 的 53 个源文件。只核对算法与接口语义，不新增绑定、不跑集中回归。继续使用现有的坐标和索引输入；输出路径、UV、面标签等是数值算法结果，不引入显示、文件格式或自定义网格对象。

| 官方包 | 源码已确认 | 真缺口或复用决策 |
|---|---|---|
| [Surface_mesh](https://doc.cgal.org/latest/Surface_mesh/index.html) | `src/compas.h` 及多个 C++ 模块使用 CGAL 半边网格作为内部表示。 | 不把半边容器、属性表、文件读写额外做成 Python API。需要拓扑结果的算法仍返回索引和属性数组。 |
| [Polygon_mesh_processing](https://doc.cgal.org/latest/Polygon_mesh_processing/index.html) | `measure.cpp` 已有面积、体积、体积质心，`slicer.cpp` 已有平面切片，`isolines.cpp` 已有标量等值线；`geodesics.cpp` 内部使用等值线细化、三角化和按约束边拆连通分量；`meshing.cpp` 内部使用面法线与锐边检测。交叉、自交等归到一个责任项，不按文档章节重复。 | 核对独立的连通分量标签/筛选、三角化、批量法线/锐边、逐面测量、点的内外分类、网格采样、Hausdorff 距离、扫描配准与碰撞查询；已有切片与等值线不得重写。最近点/AABB 不等于内外分类，也不等于双向表面距离。布尔、修复、重网格各沿用已有去重清单。 |
| [Subdivision_method_3](https://doc.cgal.org/latest/Subdivision_method_3/index.html) | `subdivision.cpp` 已直接调用 Catmull–Clark、Loop、Sqrt3。 | 缺 Doo–Sabin；保持几何位置的细分是现有方案的选项，不再增加同义函数。Doo–Sabin 的变长多边形面不能硬塞固定三角/四边矩阵。 |
| [Surface_mesh_shortest_path](https://doc.cgal.org/latest/Surface_mesh_shortest_path/index.html) | `geodesics_exact.cpp` 用 CGAL 计算顶点/投影点作为源的精确距离场、最近源和可复用求解器；只调用 `shortest_distance_to_source_points`，没有路径序列入口。 | 在现有求解器补最短路径点序列与按需的穿越单纯形索引，支持顶点及明确定位的面内查询点；不重写距离场。验收用跨三角形内部路径、多个源、不可达点及索引顺序。 |
| [Heat_method_3](https://doc.cgal.org/latest/Heat_method_3/index.html) | `geodesics.cpp` 已用 Eigen 实现热法，且对全部源施加零距离约束；Python 已有一步求解和可复用求解器。源码记录旧 CGAL 6.1.1 在多源约束上的反例，不能直接推定 6.2.1 表现。 | 普通热法距离不是缺口。不替换现用实现。先比较 6.2.1 原生内蕴 Delaunay 在非 Delaunay 网格上是否有增益，并复用多源回归验证距离语义；有独立价值再放到既有入口的选项。 |
| [Surface_mesh_skeletonization](https://doc.cgal.org/latest/Surface_mesh_skeletonization/index.html) | `skeletonization.cpp` 已调用 MCF 收缩至收敛并转骨架。两个 Python 入口共享同一调用，仅一个附带原网格顶点对应。另有二维直骨架，含义不同。 | 原生输出目前按边枚举，两端会重复，孤立骨架节点会丢。若补，给同一引擎增加索引化节点、边和逐节点对应，保留可能的单节点结果；不另做 MCF。 |
| [Surface_mesh_segmentation](https://doc.cgal.org/latest/Surface_mesh_segmentation/index.html) | 无 `sdf_values` 或 `segmentation_from_sdf_values`。等值线和连通分量拆分不是形状直径分割；形状检测的几何原语分组亦不是此算法。 | 形状直径逐面值可重用，分割可接受已算或自备标量并输出原面标签；组合入口共享这两个步骤。验收标签对应原面、分量与参数。 |
| [Surface_mesh_deformation](https://doc.cgal.org/latest/Surface_mesh_deformation/index.html) | 未发现控制点/ROI 约束形变；重网格中的光顺或投影并不提供同一合同。 | 候选：输入 ROI、控制索引及目标位置，保留原面拓扑并返回新坐标；能量方式用同一接口选项。验收控制点定位、ROI 外不动、非法约束明确报错。 |
| [Surface_mesh_parameterization](https://doc.cgal.org/latest/Surface_mesh_parameterization/index.html) | 无三角网格映射为二维 UV。二维三角剖分只从平面坐标构网，不承担展平。 | 共用带边界/切缝的数值接口，返回 UV 与原网格的对应；Tutte、LSCM、ARAP/保角保面积方案按同一输入合同归组。形变 ARAP 与参数化 ARAP 的输出用途不同。 |
| [Surface_mesh_approximation](https://doc.cgal.org/latest/Surface_mesh_approximation/index.html) | 已有 `surface_approximation.approximate_surface_vsa` 的 L2,1 面代理、原始面标签和可选网格重建。 | 原生失败、浮点拓扑检查未过时保留标签不返回网格；不替代等向重网格或边折叠。 |
| [Surface_mesh_topology](https://doc.cgal.org/latest/Surface_mesh_topology/index.html) | 已有 `SurfaceCycleTopology` 的闭三角壳边环收缩判定和单位边权最短不可收缩环。 | 返回原始顶点编号，不等同于连续测地线；边界曲面、权重与自由同伦类型暂未暴露。 |

## 既有接口的修正点

- Catmull–Clark 的原生构建端接收 `vector<vector<int>>`，但 [Python 入口](../src/compas_cgal/subdivision.py) 会先把面全部转成二维 NumPy 矩阵。三角面与四边面混用时，变长索引无法这样表示；另有 `k=0` 时仍强制走四边输出转换的问题，须定义明确的无操作/输入合同并加入回归，不能以新函数绕过。
- [MCF 绑定](../src/skeletonization.cpp) 当前直接收缩，而公开文档所需的单连通分量、闭合及有效三角面须在转入 CGAL 前检查；回归覆盖断开的两个壳和不闭合的小网格。这里的“单连通分量”仅要求连成一体，不要求拓扑单连通。
- 同一算法的内部调用、Python 输出选项和新算法分别记账。以上只做源码与 6.2.1 文档对照，不代表新能力验收；许可证和构建依赖仍需按能力逐项核验。
