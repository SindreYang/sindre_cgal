# 二维多边形、排列与包络去重核对（CGAL 6.2.1）

对照 `b22c759d2bb7847d102c49f1e1dcc8cde4e80911` 的 53 个源码文件，结合下列官方 6.2.1 算法页面逐项区分容器、原生内部调用和公开操作。输出保持坐标/索引；不引入文件读写或显示。以下是待累计的缺口与重叠判断，不是实现或回归结果。

| 官方包 | 已有或重叠 | 去重结论 |
|---|---|---|
| [Polygon](https://doc.cgal.org/latest/Polygon/index.html) | 已有 `polygon_queries` 的有向面积、简单性、凸性、绕序及精确点侧。 | 不重复容器与文件 IO；非简单环不给面积/点侧。 |
| [Polygon_repair](https://doc.cgal.org/latest/Polygon_repair/index.html) | 现有三角汤修复是 3D；CDT 接受边界但不是自交环面域修复。 | 无效环/多环按奇偶或非零绕数生成有效多面域；选择归作同一修复入口的规则选项。 |
| [Boolean_set_operations_2](https://doc.cgal.org/latest/Boolean_set_operations_2/index.html) | 已有 3D 三角网格 corefinement；无二维面域正则布尔。 | 二维带孔/多面域的并交差、异或、补及相交语义；仅点、边相触不输出零面积面域。曲边支持另在共用曲线输入层归档。 |
| [Nef_2](https://doc.cgal.org/latest/Nef_2/index.html) | 已有 `PlanarNefSet`，以环或半平面组合出保留孤立点、边、开闭边界与无界分量的平面集合。 | 只作精确集合语义及成员查询，不重复有界正则多边形布尔输出。 |
| [Nef_S2](https://doc.cgal.org/latest/Nef_S2/index.html) | 6.2.1 原生球面集合原型可编译；孤立点参与叠置会丢失选择标记，独立方向真值核对仍有差异。 | 暂不暴露或计入，待原生低维叠置语义可靠；不以平面 Nef 或球面 Delaunay 替代。 |
| [Partition_2](https://doc.cgal.org/latest/Partition_2/index.html) | 已有 CDT 产生三角形，没有分解成较大凸片或 y 单调片。 | 合并为索引化分区入口，区分凸分解（最优/近似）与单调分解；验收面积守恒、内部不重叠、无新增点。 |
| [Straight_skeleton_2](https://doc.cgal.org/latest/Straight_skeleton_2/index.html) | 已有内直骨架（有/无孔）、内外普通偏移（有/无孔）、无孔加权内外偏移及带孔/加权拉伸；原生已有几何输出。 | 候选是直接取得加权/外骨架、带孔加权偏移及其分量归属；优先扩展既有入口，不复制普通偏移或拉伸。 |
| [Minkowski_sum_2](https://doc.cgal.org/latest/Minkowski_sum_2/index.html) | 已有直骨架偏移，无两多边形 Minkowski 和。 | 圆盘膨胀/侵蚀与直骨架波前不同，边界曲线要保留信息或明确采样误差；不同分解策略只作为实现选项。 |
| [Polyline_simplification_2](https://doc.cgal.org/latest/Polyline_simplification_2/index.html) | 已有自写 XY Douglas–Peucker，逐条独立简化，不约束相互穿越。 | 原入口增加拓扑保持选择或共用后端调用约定；不是第二套默认折线简化。验收包含共享端点、近邻两线、闭环和原交点。 |
| [Frechet_distance](https://doc.cgal.org/latest/Frechet_distance/index.html) | 已有折线最近点 AABB，未计算两条有序折线的连续 Fréchet。 | 阈值判定、容差内距离与重复查询可复用判定；验收反向穿越与离散最近点相同而连续距离不同的折线。 |
| [Visibility_2](https://doc.cgal.org/latest/Visibility_2/index.html) | 已有 3D 射线/线段求交，不返回二维可见域。 | 查询点和带孔边界 → 可见域环；选择算法后端不拆重复接口，顶点/边上查询明确列入契约。 |
| [Set_movable_separability_2](https://doc.cgal.org/latest/Set_movable_separability_2/index.html) | 已有 `planar_mold_casting`，可从给定平移方向查询原始出口边，以及给出出口边的可行方向区间。 | 原生合同是单模，不是任意两刚体运动检测。 |
| [Arrangement_on_surface_2](https://doc.cgal.org/latest/Arrangement_on_surface_2/index.html) | 已有线段排列的交叉/重叠切分、完整半边与面环邻接及精确定位。 | 追溯原段源编号，不对外暴露 DCEL 编辑器；曲边尚无接口。 |
| [Surface_sweep_2](https://doc.cgal.org/latest/Surface_sweep_2/index.html) | 现有网格交线和 AABB 查询并非平面曲线集合全交点。 | 一次扫描支持任意相交判定、交点和分段等数值合同；交点、重叠区间和端点接触分别验收。 |
| [Snap_rounding_2](https://doc.cgal.org/latest/Snap_rounding_2/index.html) | 三角汤自相交修复支持迭代坐标舍入，但不是二维线段 snap rounding。 | 二维线网转固定格并保持事件连接，SR/ISR 复用一个入口；输出折线和来源，不是逐点 round。 |
| [Envelope_2](https://doc.cgal.org/latest/Envelope_2/index.html) | 已有 `segment_envelope.get_segment_envelope` 的二维线段上/下包络，不是凸包。 | 精确断点、开区间与各自产生的原始线段行号；圆弧等其他曲线待单独支持。 |
| [Envelope_3](https://doc.cgal.org/latest/Envelope_3/index.html) | 已有三角面投影到 XY 的上下包络。 | 可查询精确 z、并列原面、投影子域及边邻接；不外露垂直三角面、无限平面或球面。 |

## 合并责任与实施门槛

1. 二维谓词和环规范 → 曲线相交/排列 → 多边形修复、布尔、可见域；共享精确计算到 NumPy 的输出边界，同一退化案例只用一套基础测试。
2. 已有 [直骨架绑定](../src/native/planar/straight_skeleton_2.cpp) 的平面片重网格只服务于拉伸输出，与通用重网格候选共用检查，不能计两次。加权骨架内部被偏移调用，并不等于对应骨架图对外可用。
3. [现有折线简化](../src/native/planar/polylines.cpp) 的 XY 行为保持不变，尤其对 XYZ 输入不能把该行为写成三维保拓扑。测试需验证拓扑差异，不按函数数量补齐。
4. 未更改原生函数或测试；包级许可证与额外依赖在正式扩充前核实。范围内全部查完后再依次实现并集中跑 Windows/Linux x64、CPython 3.12。
