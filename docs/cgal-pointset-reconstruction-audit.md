# 点集、形状检测与重建去重核对（CGAL 6.2.1）

基准 `f9b5372069e40b0f5cad98fec6b70e5ebbc5c488`。检查 `src/` 全部 53 个源码文件和根构建文件；入口可通过 [Python](../src/sindre_cgal/reconstruction.py) → [nanobind/C++](../src/native/points/reconstruction.cpp) 追溯。这里是源码盘点，不是新增实现或回归通过。测试沿用 NumPy 坐标、面索引及必要的属性数组，不引入点集对象、文件读写或显示。

| 官方包 | 已有与重叠 | 候选差异与边界 |
|---|---|---|
| [Point_set_3](https://doc.cgal.org/latest/Point_set_3/index.html) | C++ 仅声明 `PointSet` 别名，实际传入 vector/list；没有公开点集容器。 | 通用容器、属性管理和文件读写不加。上游算法需要容器时内部使用，并以索引对应原输入。 |
| [Point_set_processing_3](https://doc.cgal.org/latest/Point_set_processing_3/index.html) | `pointset_outlier_removal` 调用平均间距与离群点过滤；`pointset_reduction` **实际为网格降采样**；`pointset_smoothing` 调用 Jet；`pointset_normal_estimation` 调用 PCA + MST。 | 分层自适应降采样、WLOP、双边平滑、边缘感知上采样、Jet/VCM 法线、扫描线定向、邻距与尺度估计、点集结构化是差异；不为已有语义再造入口。只估计不定向、对外部法线独立定向可由既有接口参数或共用原生实现承载。 |
| [Poisson_surface_reconstruction_3](https://doc.cgal.org/latest/Poisson_surface_reconstruction_3/index.html) | `poisson_surface_reconstruction` 已直接调 `poisson_surface_reconstruction_delaunay`；6 邻居估间距，三个原生网格参数已透传。 | 不再增加同语义 Poisson 入口。保留已有入口修失败检测、输入校验；只有有独立用途的隐式场评估才作为候选。 |
| [Advancing_front_surface_reconstruction](https://doc.cgal.org/latest/Advancing_front_surface_reconstruction/index.html) | 无同语义实现。Poisson 拟合隐式面；Alpha Wrap 构造外包络，两者不等于在采样点之间插值。 | 候选：无须法线，以输入点索引输出三角面；验收包含可有边界的采样面，不强制水密。 |
| [Scale_space_reconstruction_3](https://doc.cgal.org/latest/Scale_space_reconstruction_3/index.html) | 现有 Jet 平滑不是该包的尺度空间重建；无对应调用。 | 候选：尺度构造后建面，输出索引及其坐标语义；其 Advancing Front mesher 不单独再包装，同上游算法共享实施位置；另核加权 PCA/Jet smoother 和 Alpha Shape mesher。后者不等于 Alpha Wrap。 |
| [Polygonal_surface_reconstruction](https://doc.cgal.org/latest/Polygonal_surface_reconstruction/index.html) | 未发现候选面选择重建。既有三角网格布尔不能替代。 | 候选：点及主要平面组 → 紧凑的分片平面多边形网格；输出保留原多边形边界，不能仅用三角网格外观冒充。先核 MIP 求解依赖和 Windows/Linux wheel。 |
| [Kinetic_surface_reconstruction](https://doc.cgal.org/latest/Kinetic_surface_reconstruction/index.html) | 未发现动态空间划分 + min-cut 选面流水线。 | 同为分片平面重建，但与 MIP 路径输入、内部切分和可扩展性有别；先比较两条路径公用返回合同，不按包名重复出接口。 |
| [Kinetic_space_partition](https://doc.cgal.org/latest/Kinetic_space_partition/index.html) | 原生原型已编译，官方四片样例保存分区体积；合法对角平面 x=y 横穿盒边时 6.2.1 原生报 invalid face 后崩溃。 | 不在可靠输入范围尚未确定前暴露或计入；待上游修复或可证明的保护范围。 |
| [Shape_detection](https://doc.cgal.org/latest/Shape_detection/index.html) | PCA 法线不是分组识别，网格骨架/普通平面截交也不是形状检测；未发现 Efficient RANSAC、Region Growing 调用。 | 候选：点/网格上的几何基元分组，输出原索引及未分配元素；共享返回结构，保留 RANSAC 与区域生长的实质区别。 |
| [Shape_regularization](https://doc.cgal.org/latest/Shape_regularization/index.html) | 已有 `shape_regularization` 的三维平面及有序二维折线/闭环规则化。 | 三维正交选项需显式轴；无需 OSQP，有序轮廓不等同于未公开的任意线段 QP。 |
| [Optimal_transportation_reconstruction_2](https://doc.cgal.org/latest/Optimal_transportation_reconstruction_2/index.html) | 已有 `transport_reconstruction.reconstruct_pointset_2d` 加权最优传输重建。 | 返回图边、孤立点和来源；折叠预算、目标节点和容差同一接口，不与 Alpha Wrap 闭轮廓混用。 |

## 既有入口优先修，不新增同义入口

1. **网格降采样被标成分层。** `pointset_reduction` 原生说明写 hierarchy，实际调用 `grid_simplify_point_set`；Python 说明又描述为离群过滤。更正两个说明，保留网格为默认；分层测试应能与固定网格分桶区分。
2. **法线邻域边界违反原生前置条件。** `neighbors < 1` 分支把原值传给 [compute_average_spacing](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/compute_average_spacing.h)；定向计算了 `orientation_neighbors` 却传入原值。[上游 MST](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/mst_orient_normals.h) 和平均间距要求 `k >= 2`。回归需覆盖 0、1、负邻居及少点输入，不能依赖发布构建里是否启用 CGAL 前置检查。
3. **Poisson 忽略布尔返回。** 原生调用可报告失败，绑定仍转换网格；Python 在范数为零时仍归一化。对非有限点/法线、零向量、原生 false 建立确定错误，将正常球面重建与失败输出明确区分。

回归阶段沿用 `tests/test_reconstruction_pointset_*.py` 和 `tests/points/test_reconstruction_poisson_surface_reconstruction.py`，再加入上述契约和每个实质缺口的几何测试。先在完整范围去重，再按依赖顺序补齐；最终只对 Windows/Linux x64、Python 3.12 集中回归。许可证和求解器分发核验独立记录；本次不修改原生绑定、未运行回归。
