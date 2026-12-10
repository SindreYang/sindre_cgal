# CGAL 6.2.1 上游对照测试

另见[同输入 C++/Python 结果对照](upstream-result-parity.md)，与本页的改写用例分开统计。

对照版本为 [CGAL v6.2.1 完整源码和测试树](https://github.com/CGAL/cgal/tree/v6.2.1)；
构建仍使用固定哈希的官方发行归档。Python 项目只覆盖已交付的 112 个包的公开接口。
此页把原始上游夹具的独立实跑，与加入 Python 回归的等价用例分开，不能将两者相加
说成官方 C++ 测试通过数或 112 个包的逐条覆盖。未公开的自定义 traits、概念、
并行入口及交互示例等并非承诺的 Python API。

## 已验证基线

在 [基线整包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/48477528913)
中，提交 693c4b1 的 Linux x86_64 和 Windows x64 wheel 用 CPython 3.12 独立安装，
各通过 **1919** 项。以下扩充另行集中验证，不能沿用该基线的结论。

| 组 | 官方参考路径 | 加入自动回归的 Python 检查 | 独立上游样本与边界 |
|---|---|---|---|
| 四面体与体网格 | [Triangulation_3](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation_3/test/Triangulation_3)、[Mesh_3](https://github.com/CGAL/cgal/tree/v6.2.1/Mesh_3/test/Mesh_3)、[Tetrahedral_remeshing](https://github.com/CGAL/cgal/tree/v6.2.1/Tetrahedral_remeshing/test/Tetrahedral_remeshing) | Delaunay 空球、规则剖分空幂球和隐藏站点；零/等权退化到 Delaunay；秩不足拒绝；闭合椭球网格正体积/拓扑；保护边界的球体重网格。 | 原始球/立方体体网格及 sphere.mesh 已在 Linux 实跑，核对正向性、边界和体积；未复制原始夹具。不涉及有状态遍历、并行插入、自定义隐式域或 sizing callback。 |
| 曲面修复与布尔 | [Polygon Mesh Processing](https://github.com/CGAL/cgal/tree/v6.2.1/Polygon_mesh_processing/test/Polygon_mesh_processing) | 索引接触与真实自交分开、Hausdorff 内部极值、闭壳与空腔布尔、面来源、三面相交切分、任意平面裁剪；完整校验索引，空操作数不进入原生内核。 | Linux 原版夹具独立验证 28 项：4 个自交、21 个 snap rounding、3 个大网格 corefinement。绑定不重现任意 CGAL visitors/property-map 回调。 |
| 二维剖分与排列 | [Triangulation_2](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation_2/test/Triangulation_2)、[Arrangement_on_surface_2](https://github.com/CGAL/cgal/tree/v6.2.1/Arrangement_on_surface_2/test/Arrangement_on_surface_2)、[Polygon](https://github.com/CGAL/cgal/tree/v6.2.1/Polygon/test/Polygon) | 原样交叉网格、已预切分约束、重合线、低维、非整交点、圆弧、凹环和长共线边。校验 60 段约束、72 个面与实际域面积；闭合普通约束不挖孔；Mesh_2 凹孔在 Lloyd 开关下均保留。 | 独立 Linux 验证官方 20 万点长边警戒用例，常规 CI 用构造的 2 万点变种。不是任意 traits、拓扑容器或 C++ 插入句柄的测试。 |
| 点集、空间查询和重建 | [Point Set Processing](https://github.com/CGAL/cgal/tree/v6.2.1/Point_set_processing_3/examples/Point_set_processing_3)、[Spatial Searching](https://github.com/CGAL/cgal/tree/v6.2.1/Spatial_searching/examples/Spatial_searching)、[Poisson](https://github.com/CGAL/cgal/tree/v6.2.1/Poisson_surface_reconstruction_3/examples/Poisson_surface_reconstruction_3) | 12,288 点近远邻与解析穷举、八叉树、盒体包含/边界/最近点、不同降采样、推进前沿面积/拓扑、尺度空间去噪、Poisson 椭球误差/体积。 | Poisson 仍依赖采样和参数：精确共球对照可能有开放边，严参数未在 12 秒内完成；不承诺任意输入水密或实时。没有将这次探索变成不稳定的计时断言。 |
| 代数与优化 | [Polynomial](https://github.com/CGAL/cgal/tree/v6.2.1/Polynomial/test/Polynomial)、[Algebraic Kernel](https://github.com/CGAL/cgal/tree/v6.2.1/Algebraic_kernel_d/test/Algebraic_kernel_d)、[QP Solver](https://github.com/CGAL/cgal/tree/v6.2.1/QP_solver/test/QP_solver) | 精确导数 GCD/重因子重构、稀疏次数、紧邻/重根区间、实数输入契约；半空间投影最优性证据、尺度顺序不变量和不可行性。 | 不映射未绑定的多变量/模域求解、任意代数对象、通用 Hessian/MPS 解析与全套 LP/QP 参数。 |

五个常规对照测试模块本地共 109 项通过（Linux CPython 3.12，尚非最终 wheel）。
新增的常规测试使用独立构造的数据，不依赖仓库之外的下载或临床数据。
完整发行验收仍要求实际 wheel 的 Windows/Linux 独立安装与无跳过的目标用例。
