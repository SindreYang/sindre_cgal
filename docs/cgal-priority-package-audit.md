# CGAL 6.2.1 首批算法去重核对

源代码基线：`67a6c26037a1c0d69b2972264d1f9fc5bd430afc`。以下对照 5 个优先包的官方公开能力与本仓库接口。它不是 126 包审计完成标记；清单只记录结论与候选缺口，暂不启动实现或回归。已有实现分为已验基线、未验增量和仅供内部调用。无需逐个绑定 C++ 重载。

| 官方包 | 已有或组合覆盖 | 尚未确认有独立入口；保留为缺口候选 | 不重复的边界 |
|---|---|---|---|
| [3D Alpha Wrapping](https://doc.cgal.org/latest/Alpha_wrap_3/group__PkgAlphaWrap3Ref.html) | `repair.alpha_wrap` 覆盖三角面集合；`alpha_wrap_points` 点集重载已写待验 | 高级配置若带来可验证的独立能力，后续核对 CGAL 对应参数 | NumPy 三角网格可直接作为 triangle soup 输入；不为同一几何语义再加仅接收 Mesh 对象的入口。外壳重建不同于保形修复。 |
| [Mesh Repair](https://doc.cgal.org/latest/PMP_Mesh_repair/group__PkgPMPMeshRepairRef.html) | `clean_triangle_soup` 增量组合合并重复坐标和面、移除退化面及孤立点；`orient_triangle_soup` 是拒绝复制顶点的严格增量 | 有向参考面片、封闭网格朝外及体积判定；非流形检测与显式拆分；边界缝合；独立补洞及边界点构面；近退化面处理 | 清理组合已含的低级操作不机械再包。绕序一致、朝外和体积边界不同。I/O 不纳入；网格/面片集合间转换仅有明确算法合同才考虑公开。 |
| [Boolean Operations](https://doc.cgal.org/latest/PMP_Boolean_operations/) | 现有并／交／差、交线、网格分割、平面截线；`autorefine` 是现有面片自相交切分和坐标舍入入口 | 平面/盒/网格裁剪与平面/盒分割；两输入同时返回共形网格；一次共享计算同时输出多种布尔结果 | 单项并交差与现有面来源/边线变体保留，不另外包同语义。平面截线只返回线，不能算裁剪；连续布尔不等于共享一次 corefinement。 |
| [Polygonal Mesh Remeshing](https://doc.cgal.org/latest/PMP_Remeshing/) | `trimesh_remesh` 已用各向同性重网格化；`extrude_skeleton` 内部用平面区域重网格，但不暴露通用输入 | 独立平面区域重网格、区域细化/公平化、表面平滑、ACVD 或 Delaunay 全局重网格、任意三角表面拉伸 | 不再重复绑定同一各向同性入口；若仅缺 sizing field 或约束选项，先扩充原入口。直骨架拉伸不是任意三角表面拉伸。 |
| [AABB Tree](https://doc.cgal.org/latest/AABB_tree/group__PkgAABBTreeRef.html) | 旧有曲线与网格最近点、按法线投影；增量 `TriangleAABBTree` 复用树并回传面号、平方距离、有限线段全部命中的面号 | 独立交点/重叠线段数据（现有增量只有面号）；2D 原语查询和有明确用户收益的其他原语 | 最近点和已有法向投影不重做；不公开 traits、primitive 模板及迭代器。要扩展现有树先检查返回合同，不开一套平行接口。 |

自相交检测与切分分属不同官方章节：`triangle_soup_self_intersections`/布尔检测对应 [PMP 交集谓词](https://doc.cgal.org/latest/Polygon_mesh_processing/group__PMP__intersection__grp.html)，`autorefine_triangle_soup` 的原生算法由布尔运算手册介绍，修复手册只是交叉引用。审计时只计一次。Repair、Alpha Wrap 3D、AABB 的官方参考页均标 GPL；这不是完整的发布许可审核。
