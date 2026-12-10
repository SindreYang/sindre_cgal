# CGAL 6.2.1 扩充验收账

## 统计口径

[包级计数](cgal-binding-package-count.md)统计具有至少一个可用 Python 原生算法的包，不是包内全函数覆盖率。[功能台账](stable-cgal-coverage.md)和分类审计记录具体接口、输入范围、输出及证据。内部调用或测试不算 Python 入口，只有专项通过的扩充也不等同于正式验收。

官方 126 包中三个显示包不纳入（`GraphicsView`、`CGAL_ipelets`、`Basic_viewer`）。其余 123 为固定统计分母，不因为暂缓或不独立包装而缩小分母。

## 未单列 Python 算法的 29 个包

| 状态 | 包 | 当前理由和重新评估条件 |
|---|---|---|
| 内部数值支撑，不单独包装 | `Algebraic_foundations`、`Number_types`、`Modular_arithmetic`、`Polynomial` | 不把模板概念、基础数值类型、系数容器、CRT 本身做成第二套 NumPy/代数库。已公开值的精确几何谓词与一元实根隔离由实际算法承载。出现不可由已有数值入口表达的几何合同再评估。 |
| 内部通用支撑，不单独包装 | `QP_solver`、`Solver_interface`、`STL_Extension`、`BGL`、`Property_map`、`Circulator`、`Miscellany` | 求解器/适配层、容器/图操作、属性和迭代器留在 C++；凸包距离、图构建、拓扑输出不受此限制。只在独立、可说明的几何用例中开放对应方法。 |
| 内部几何容器，不单独包装 | `Polyhedron`、`HalfedgeDS`、`Surface_mesh`、`Combinatorial_map`、`Generalized_map`、`TDS_2`、`TDS_3`、`SMDS_3`、`Point_set_3` | 一般网格、点集、剖分数据结构作算法内部支撑，数组合同暴露有用的单元、标签、属性和邻接。不把容器句柄当算法覆盖。若发现独立的稳定应用合同，按该行为评估。 |
| I/O 支撑，不纳入 | `Stream_support` | 继续用 NumPy 原生数组；不新增文件读取、写入及序列化。 |
| 旧接口，不重复新增 | `Convex_hull_d`、`Surface_mesher` | CGAL 已弃用；现有 dD 剖分提供高维凸包面，新曲面生成由 `Mesh_3` / `Isosurfacing_3` 等承载。按新后端测额外稳定语义，不回绑旧后端。 |
| 上游或依赖暂缓，仍非已覆盖 | `Nef_S2` | 6.2.1 独立 C++ 程序在两个精确三维方向上复现 XOR 的成员标记错误；涉及孤立单元的叠置不稳定。待原生修复并通过可复现方向真值测试；不替换成球面剖分。 |
| 上游或依赖暂缓，仍非已覆盖 | `Triangulation_on_hyperbolic_surface_2`、`Periodic_4_hyperbolic_triangulation_2` | 固定源码的含平方根内核头明确要求 CORE 或 LEDA，当前 wheel 构建不具备。评估许可证和双平台依赖后再测，普通圆盘双曲 Delaunay 不算替代。 |
| 上游或依赖暂缓，仍非已覆盖 | `Polygonal_surface_reconstruction` | 需要原生 MIP 后端；官方示例只接受真实的 SCIP 或 GLPK；锁定的构建依赖和干净环境均没有这两套后端，不能以仅输出候选面代替最终选择。不为单模块静默引入新的 wheel 运行依赖。待批准且证实平台、许可证和依赖装入方案后，验实际分片平面重建。 |
| 上游或依赖暂缓，仍非已覆盖 | `Kinetic_space_partition`、`Kinetic_surface_reconstruction` | 6.2.1 KSP 原型在合法 x=y 平面横穿外盒边时发生原生崩溃。重建源码直接调用同一分区及单元复形导出；没有单独声称复现完整重建崩溃，但共享路径不算可验收。待支持域有可证明的保护条件或上游修复，先复验四片官方样例和合法对角反例，再验真实重建。 |

挡住的原生路径不是“排除”也不是“实现”；尤其不能把 MIP 或 Kinetic 替换成网格布尔后记为通过。实用且稳定的接口亦可在已计入包中继续扩展，如指定洞填充与带权周期剖分。

## 集中验收

1. 锁定待验收分支提交、官方 CGAL 6.2.1 下载 SHA256 和依赖版本。
2. Windows x64、Linux x64 分别用 CPython 3.12 构建 wheel、在干净环境安装并运行仓库全套 tests，记录安装版本、ABI、CI 运行与测试结果。拉取请求只验证构建及安装，不上传公开二进制 wheel；安装验证不依赖源码目录或开发虚拟环境。先用轻量检查验 Python 源码，不在同一流水线重复编译原生源码；其他 Python 版本和 macOS 不计入。
3. 单独核对用户调用路径、边界值、退化输入和真实几何。新增失败要区分编译、平台、测试不稳定和算法缺陷；补相应回归，不靠跳过测试。
4. 双平台通过后仍须依法核对打包及第三方许可证义务，并由维护者决定是否合并或发布。CI 排队、运行中和旧提交的结果均不构成通过。
