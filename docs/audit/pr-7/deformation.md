# 曲面形变：五个历史模式的复核

[回到审计说明](README.md) · [#7 形变原文](history/cgal-algorithm-completeness-deformation.md.txt) · [CGAL 6.2.1 官方头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_deformation/include/CGAL/Surface_mesh_deformation.h)

核对提交 `ea99e17` 的 [Python 签名与检查](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/sindre_cgal/deformation.py#L19-L41)、[原生策略分派与预处理](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/src/surface_deformation.cpp) 和 [已入库回归](https://github.com/SindreYang/sindre_cgal/blob/ea99e17bb6dd39aac52263dba0b923bbceddfe2c/tests/test_surface_deformation.py)。这里不将源码审阅计为新的单项双平台验收。

| 模式 ID | 当前核对结果 |
| --- | --- |
| `DEF-ARAP-01` | `deform_mesh(method="arap")` → `CGAL::ORIGINAL_ARAP`；ROI 外顶点保持、控制点到达目标。 |
| `DEF-SPOKES-01` | 默认 `method="spokes_and_rims"` → `CGAL::SPOKES_AND_RIMS`；使用同一硬约束合同。 |
| `DEF-SRE-01` | `method="sre_arap"` → `CGAL::SRE_ARAP`；未指定平滑权重时取 0.02，与接口约定的原生默认一致。 |
| `DEF-SRE-02` | **不是缺口**。显式的非负有限 `sre_arap_alpha` 会传给 `set_sre_arap_alpha`；其他方法显式传入会报错。已有默认等价、自由顶点响应、非法值等测试。 |
| `DEF-SPOKES-02` | 当前 `deform_mesh` 入口每次调用构造求解器并运行 `preprocess()`，不返回可跨调用复用的句柄。跨步骤复用/重置参考形状仍是独立需求，**不据此断言全库都没有等价接口**，也不在三种策略下重复计数。 |

**使用边界：**返回与输入顶点顺序相同的新坐标，不改变面连接；硬约束达成不等于没有自相交、满足最小壁厚或通过临床验收。将来若确有交互式多次形变需求，再用相同网格、ROI、控制点和目标序列，分别验证跨调用状态及独立原生结果。
