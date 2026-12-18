# 曲面形变：算法与模式审计

审计快照：`2cba97ff65356e8f73c693cbe470dc0584c87203`。包：`Surface_mesh_deformation`。版本及原生证据：[CGAL 6.2.1 固定头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_deformation/include/CGAL/Surface_mesh_deformation.h#L46-L52)；包为 GPL。仓库证据：[Python 入口](../src/sindre_cgal/deformation.py)、[原生调用](../src/surface_deformation.cpp)、[测试源码](../tests/test_surface_deformation.py)。本轮只核对源码，不执行原生测试；现有测试不代表当前双平台验收。

| 算法 ID | 模式 ID | 原生能力 | 当前实现与限制 | 结论 |
|---|---|---|---|---|
| DEF-ARAP | DEF-ARAP-01 | `ORIGINAL_ARAP`，ROI 与硬位置控制点 | `deform_mesh(method="arap")` 直接实例化对应策略；原始顺序返回新顶点、ROI 外不动；只接受三角网格。现有参数化测试验证控制点到达与 ROI 外点保持 | 已实现待验 |
| DEF-SPOKES | DEF-SPOKES-01 | `SPOKES_AND_RIMS`，ROI 与硬位置控制点 | `deform_mesh(method="spokes_and_rims")` 直接实例化对应策略，默认方法；同一参数化测试有覆盖 | 已实现待验 |
| DEF-SRE | DEF-SRE-01 | `SRE_ARAP`，原生默认旋转平滑权重 | `deform_mesh(method="sre_arap")` 直接实例化对应策略，沿用原生默认 `alpha=0.02`；同一参数化测试有覆盖 | 已实现待验 |
| DEF-SRE | DEF-SRE-02 | [可调旋转平滑权重](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_deformation/include/CGAL/Surface_mesh_deformation.h#L927-L935) | 当前 Python 与原生形变入口无此参数，未调用 `set_sre_arap_alpha`；独立的 UV 参数化不是此模式 | 已提交独立 [PR #9](https://github.com/SindreYang/sindre_cgal/pull/9)；扩现有入口，保持默认；固定提交 `febfefc3` 在 Linux/Windows CPython 3.12 的原生 wheel 回归各 2,042 项通过（[Linux](https://github.com/SindreYang/sindre_cgal/actions/runs/49123402001/job/151109740070)、[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49123402001/job/151109740059)），均含形变专项；PR 未合并 |
| DEF-SPOKES | DEF-SPOKES-02 | [跨多次变形复用预处理及初始几何的状态式工作流](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_deformation/include/CGAL/Surface_mesh_deformation.h#L778-L840)，同样适用于另外两种策略 | 当前每次调用重新建网格和求解器。绝对控制位置可表达单次刚体变换，但不能复用同一预处理状态或重设参考几何；无须为等价单步变换另包装 `rotate`/`translate` | 候选缺口；评估真实场景，再决定是否暴露持久对象 |

`DEF-SPOKES-02` 为三种策略共用的工作流，其他算法只交叉引用，不能重复计数。自定义权重策略影响几何结果，先做纳入评估；通用求解器适配、模板类型和查询辅助接口不作为额外形变算法计数。形变不保证防自交、碰撞检测或最小壁厚；这些不是 CGAL 这三个模式的功能承诺。

### 最小验收矩阵

- 对 3 个已有能量策略使用同一网格、控制点和 ROI 比对原生基准；检查 ROI 外顶点、控制点、面连接和输入不变。
- 补测无控制点、约束不充分的可动连通分量、孤立或重复索引、非有限目标、空网格、迭代和收敛参数边界；验证不会崩溃或默默改变拓扑。
- 参数补齐后，默认必须等价于未传；非零 `alpha` 用可区分的非平凡网格与固定版本 C++ 对照，零与非法值单独验。Windows/Linux x64 CPython 3.12 均通过后才标记验收。
