# CGAL 6.2.1：怎样读 #7 审计台账

想知道一个 Python 接口能否调用，先查[当前提交的 API 参考](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/docs/api/reference.md)；要追溯某项判断的官方合同和来历，再查本目录。这里整理的是 [#7](https://github.com/SindreYang/sindre_cgal/pull/7) 的历史审计证据，不是本版待开发清单。

**适用版本：**实现与接口核对基于 `ea99e17`；旧稿固定为 `9994ed9`。这是文档交接，不是重新跑过整套编译或每一个算法。

## 查资料

| 你要查什么 | 入口 |
| --- | --- |
| 一个 CGAL 包是否在本次范围内，旧审计核到哪一步 | [逐包索引（126 个包名）](packages.md) |
| 给定几何功能，当时核对过哪些上游头文件、接口和边界 | [首轮证据的 105 个章节](evidence.md) |
| ARAP 等形变模式究竟支持哪些参数，哪些还需核实 | [曲面形变：更新后的五条判定](deformation.md) |
| 当时如何给算法和模式编号、去重，怎样区分实现和验收 | [原始审计定义](history/cgal-algorithm-completeness.md.txt) |

## 这些数字不能互换

| 统计对象 | 核对结果 | 怎样解释 |
| --- | ---: | --- |
| 旧审计队列 | 126 条包记录：123 条纳入清点；另 3 个显示包排除 | 123 条中，6 条当时标为审计完成、106 条部分核对、11 条已核明排除理由。这是当时的文档状态，不是代码覆盖率。[逐行来源](packages.md) |
| 旧稿记录的模式编号 | 1,378（历史去重计数） | 收录独有记录及交叉引用，不等于 1,378 个缺口；不是全 CGAL 算法的分母。[原始口径](history/cgal-algorithm-completeness-queue.md.txt#L3-L7) |
| [功能集成 #73](https://github.com/SindreYang/sindre_cgal/pull/73) | 780 个模式纳入、7 项既有或等价、13 项暂缓 | 三组相加为本批盘点的 800 项。不能用 780 除以 1,378 计算覆盖率，也不能说 780 项各有独立的官方验证。 |
| [同一 Linux 原生 wheel 的项目回归](https://github.com/SindreYang/sindre_cgal/actions/runs/50057395727/job/154319049174) | 3,390/3,390 通过 | 安装后的项目测试；不按测试条数推算算法数。 |
| [同输入官方源码对照](https://github.com/SindreYang/sindre_cgal/actions/runs/50057395727/job/154319049174) | 85/85 通过；50 个官方夹具哈希通过，6 个独立原版参考程序 | 固定 CGAL 6.2.1；这是已对照的子集，不是全量模式的逐一一致性证明。[上游固定版本](https://github.com/CGAL/cgal/tree/v6.2.1) |
| 最终交付 | [Windows / manylinux 安装包验收](https://github.com/SindreYang/sindre_cgal/actions/runs/50198457343) | 与上述中间 Linux 回归分开。发布状态请看该任务和 [Releases](https://github.com/SindreYang/sindre_cgal/releases)，这里不将发布准备视为已发布。 |

## 已纠正的旧状态

| 旧问题 | 本次核对 | 实现或回归证据 |
| --- | --- | --- |
| [#24](https://github.com/SindreYang/sindre_cgal/pull/24) 点云离群点剔除比例 | 旧 PR 的提交已直接进入主线。现有入口接受 `max_remove_percent`，无须重提。 | [Python](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/sindre_cgal/reconstruction.py#L226-L264) · [原生阈值](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/reconstruction.cpp#L68-L101) · [边界测试](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/tests/test_reconstruction_pointset_outlier_percentage.py) |
| [#31](https://github.com/SindreYang/sindre_cgal/pull/31) K-means++ 过量簇数 | 旧 PR 的提交已直接进入主线。聚类数超过归一化后的不同有效分值数时显式失败，不进入无法完成的播种循环。 | [原生保护](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/mesh_segmentation.cpp#L129-L141) · [退化输入回归](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/tests/test_mesh_segmentation.py#L81-L123) |
| [#71](https://github.com/SindreYang/sindre_cgal/pull/71) 点云平面区域生长 | 同一功能由 #73 纳入；可选球形半径邻域，默认 K 近邻不变。 | [Python](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/sindre_cgal/shape_detection.py#L11-L51) · [原生](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/shape_detection.cpp) · [回归](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/tests/test_shape_detection.py) |
| [#72](https://github.com/SindreYang/sindre_cgal/pull/72) Loop 保几何细分 | 同一功能由 #73 纳入；`preserve_geometry=True` 是可选模式，不改变默认平滑。 | [Python](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/sindre_cgal/subdivision.py#L77-L110) · [原生](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/subdivision.cpp) · [回归](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/tests/test_subdivision.py) |
| 形变旧稿称 SRE-ARAP 旋转平滑权重尚未公开 | 现有 `sre_arap_alpha` 已进入原生求解器，不再列缺口。 | [五条模式的判定及边界](deformation.md) |

## 如何维护剩余项

- 历史表中的“候选缺口”“PR 未合并”“已实现待验”均为**当时**的结论，不能直接转成今天的任务。四份原文件在本分支逐字保留为文本，不把旧状态发布为当前 API 文档。
- 对尚要判定的唯一模式，记录固定版本上游合同、当前 Python→绑定→原生调用链、适用输入、测试与平台。已由其他接口或组合实现时注明等价条件；仅有同名入口或绿色 CI 不等于语义或数值一致。
- 包、算法、模式、测试和独立上游对照分别统计；支撑类型、同义重载、别名或不可用依赖不为凑数重复算作新算法。遇到未核尽的全库分母，不给“100%”结论。
- 中间验证使用 Linux CPython 3.12；Windows 与 Linux 的最终组合验证以同一冻结版本的两份 wheel 为准。本次不改变代码、依赖、CI 或发布范围。
