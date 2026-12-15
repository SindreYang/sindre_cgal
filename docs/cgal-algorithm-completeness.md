# CGAL 6.2.1 算法完整性专项

## 目标与范围

在现有 112/123（91.1%）包级覆盖基础上，逐包、逐稳定公开算法、逐有独立用途的功能模式审计，补齐通用原生能力。口腔 CAD 相关优先，其他包不得因此永久遗漏。版本固定为仓库当前 CMake 基线 CGAL 6.2.1，引用固定 tag 的官方手册源码、头文件及示例。继续采用 C++20、Nanobind、NumPy 和既有模块布局，Windows/Linux x64、CPython 3.12。排除显示相关包；内部类型、重复重载、已废弃或实验性功能逐项论证，不默认将编译困难等同排除。

相关文档：[包级基线](cgal-6.2.1-package-inventory.md)、[包级计数](cgal-binding-package-count.md)、[历史入口对照](cgal-existing-api-audit.md)、[优先包历史审计](cgal-priority-package-audit.md)、[本专项包队列](cgal-algorithm-completeness-queue.md)。

## 统计口径

| 维度 | 分子 / 分母 | 当前状态 |
|---|---|---|
| 包入口覆盖 | 至少一个公开原生入口的包 / 123 个范围内包 | 历史 112/123，91.1% |
| 算法清单审计进度 | 完成算法与模式清点的包 / 123 | 6 核对完成、106 部分核对、11 排除范围已核对、0 未开始 |
| 算法实现覆盖 | 有完整核心合同的唯一原生算法 / 已审计纳入算法 | 分母尚未建立，不报百分比 |
| 功能模式实现覆盖 | 有真实原生实现的纳入模式 / 已审计纳入模式 | 分母尚未建立，不报百分比 |
| 双平台验收覆盖 | 所需平台测试均通过的纳入模式 / 已审计纳入模式 | 待建立证据 |
| 缺口关闭 | 已验收缺口 / 已确认缺口 | 本专项起始未关闭 |

同一算法按实际输入/输出及运算语义去重，重载或命名不同不增加算法数。模式指改变实质行为的公开配置，例如尺寸场、约束、局部选区、误差策略或输出几何合同，而非所有参数取值的笛卡尔积。算法有部分模式时明确标记部分，不因一个入口存在宣称完整。仅内部使用、自有算法、组合调用及替代算法单独标注；组合语义完全等价时可以覆盖模式，但不能冒称原生算法。审计未穷尽时，报告已审计子集的分子分母及未审包数，禁止将部分百分比冒充全库覆盖。

## 逐项工作流和数据合同

每个包按固定 tag 官方 package reference、公开头文件及示例枚举稳定公开算法和有意义模式；逐项追踪 Python API → nanobind → C++ CGAL 调用 → 测试。查现有 PR 避免重复。按以下字段登记，每个算法 ID 和 mode ID 在全库唯一，跨包交叉引用去重：

- 包 ID、算法 ID、模式 ID、官方版本和固定源码/参考链接。
- Python 入口、原生调用、实际约束和参数限制、依赖与许可证。
- 状态：待审计、候选缺口、确认缺口、已实现待验、已验收、排除。未完整搜索全库只能列候选；已绑定但缺证据不计已验收。
- 实现 PR/commit、专项测试文件与 Windows/Linux CI 链接、真实网格/性能/精度记录（适用时）。
- 排除理由及重新评估条件；不得将失败、难编译、低优先级当成排除。

包审计完成要求官方公开能力全部登记并逐项有结论（允许尚有待开发缺口）；包验收完成要求所有纳入模式实现且满足验收。只在已审计集合明确分母后计算统计。

## 首批实质差距（基线 main，未验收）

以下依据当前主分支源码及历史台账，不假设其他功能均缺失。PMP_Remeshing 的 #6 独立进行，不重复开发。当前只确认列出接口的参数范围，未完成全库逐项穷举。

| ID | 包 / 官方能力 | 现有接口或证据 | 当前结论 | 处理 |
|---|---|---|---|---|
| REM-01 | PMP_Remeshing / isotropic_remeshing 固定边长 | [meshing.py](../src/sindre_cgal/meshing.py)、[meshing.cpp](../src/meshing.cpp) | 已绑定，验收需关联最新证据 | 复用 |
| REM-02 | PMP_Remeshing / Adaptive_sizing_field | 同一接口已支持曲率自适应尺寸场 | [#6](https://github.com/SindreYang/sindre_cgal/pull/6) 已合并至 `0ff0fec`；[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49401560831/job/152052792347)／[manylinux](https://github.com/SindreYang/sindre_cgal/actions/runs/49401560831/job/152052792163) CPython 3.12 安装轮包各 2,397 项通过（含 13 项重网格）；无新增同输入 C++ oracle | 复用 |
| REM-03 | PMP_Remeshing / face range 局部选区 | trimesh_remesh 无 face_indices，原生调用全体 faces | 此入口确认缺少选区模式；全库独立等价入口待核查 | P0，优先扩原入口 |
| REM-04 | PMP_Remeshing / edge constraint map | trimesh_remesh 支持边界、锐边角、keep_points；无任意边索引 | 此入口确认缺任意受限边；全库等价入口待核查 | P0，显式索引及接缝约束 |
| REM-05 | PMP_Remeshing / angle_and_area_smoothing | [mesh_angle_smoothing.py](../src/sindre_cgal/mesh_angle_smoothing.py) 明确仅角度，面积需要 Ceres | 该入口确认缺面积模式；依赖及全库等价入口待核查 | P0，评估依赖，不无故增加默认重依赖 |
| REM-06 | PMP_Remeshing / 区域 refine、fair、平面重网格等 | [历史优先审计](cgal-priority-package-audit.md) | 候选缺口，需重新核对当前代码 | P0 |
| VOL-01 | Tetrahedral_remeshing / 尺寸场、单元选区、特征约束 | [tetrahedral_remeshing.py](../src/sindre_cgal/tetrahedral_remeshing.py) 仅固定尺寸、材料、边界重划开关 | 该入口未公开上述模式；官方支持形式及全库覆盖待核查 | P0 |
| REP-01 | PMP_Mesh_repair / 近退化、缝合、非流形、补洞各模式 | 历史台账及 [API 参考](api/reference.md) 已列部分修复入口 | 候选审计项，不将已有补洞误列缺失 | P0 |
| BOOL-01 | PMP_Boolean_operations / corefine、clip、split | [历史优先审计](cgal-priority-package-audit.md)、[API 参考](api/reference.md) 已有并交差、平面裁剪等 | 候选审计项，核对输出映射、同次共形及裁剪输入类型 | P0 |
| DIST-01 | Polygon_mesh_processing / Hausdorff 及距离模式 | [API 参考](api/reference.md) 已列 get_mesh_hausdorff_distance | 已有公开入口；有向/双向、误差界及其他模式待核对 | P0 |

固定版本上游源码：[PMP_Remeshing](https://github.com/CGAL/cgal/tree/v6.2.1/PMP_Remeshing)、[PMP_Mesh_repair](https://github.com/CGAL/cgal/tree/v6.2.1/PMP_Mesh_repair)、[PMP_Boolean_operations](https://github.com/CGAL/cgal/tree/v6.2.1/PMP_Boolean_operations)、[Tetrahedral_remeshing](https://github.com/CGAL/cgal/tree/v6.2.1/Tetrahedral_remeshing)。这些是审计入口，不表示本次已核完上游全部模式。

## 首批源码核对进展

- [逐项原生证据和缺口](cgal-algorithm-completeness-first-pass.md)：修复、布尔、重网格、平滑、简化、距离/AABB、近邻、重建与体网格。区分现有绑定、组合语义、内部用法与真实缺口。
- [曲面形变](cgal-algorithm-completeness-deformation.md)：三个 CGAL 原生策略已有绑定；SRE-ARAP 的旋转平滑权重未公开；测试存在但本轮未执行。
- 以上包均仍属部分核对，保留完整算法与模式分母待定。已有的 11 个包级排除决定不得因纳入审核队列而自动解除；仅核对理由与再评估条件。

## 推进批次

1. P0：网格修复、布尔、重网格、平滑、简化、距离/AABB、重建、体网格；同时审查已有原生接口的非法输入及数据丢失风险。
2. P1：三角剖分、凸包、曲面变形、点云、二维多边形、空间查询等；并行按无冲突模块分批。
3. P2：剩余稳定公开算法和支撑包可复用独立语义，逐项核实排除理由。
4. 实现缺口使用小范围独立 PR，专项文档维护唯一总台账；公共入口优先补参数，不做重复包装。发布前集中全量回归。

## 验收

- 算法先核实官方合同；正常、边界、空输入、非法索引、退化、非流形、失败行为及原有回归按适用性覆盖。
- 关键原生几何：禁止崩溃、静默丢面、非法输出、隐式破坏原数据。固定约束、属性/索引映射按合同检查。
- 口腔几何优先使用可授权分发的真实牙冠、牙列、薄壁和局部裁剪样例；对比双向距离、颈缘、最小角、自交、耗时和内存。原生输入前置条件与业务合格门槛分开，不以重建替代无损修复。
- Windows/Linux x64 CPython 3.12 专项 CI，必要时隔离崩溃测试；按影响范围回归，不重复无关测试。发布时全量回归及许可证/ABI 验收。
- 本专项启动提交只建立工作队列、首批差距及长期规则，无算法实现或新测试通过声明；后续按实际证据更新状态。
