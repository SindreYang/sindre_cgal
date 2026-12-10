# CGAL 6.2.1 同输入结果对照

已有的 [109 项 Python 改写用例](upstream-regression-audit.md) 继续保留。本轮新增的是独立的直接对照：原始上游输入交给单独编译的 CGAL C++ 程序及 `sindre_cgal` wheel。两套实现不共享 Python 的绑定路径。所有原始夹具用固定 Git 提交和逐文件 SHA256 核对，参见[对照测试说明](../validation/upstream/README.md)。

| 公开接口 | 上游原始输入/测试 | 比较项 |
| --- | --- | --- |
| `boolean_*_mesh_mesh`（普通、交线、面来源）；`boolean_chain*` 的常规布尔和 XOR 分支 | [PMP_Boolean_operations / data-coref](https://github.com/CGAL/cgal/tree/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/data-coref)：共面、内切、边接触、顶点接触的立方体 | CGAL 成败、合法空结果、封闭性、面积、体积和交线坐标；来源面用独立几何检验。链只验指定操作及模式，不是任意多步组合覆盖。 |
| `get_self_intersections`、`has_self_intersections` | [官方自交面汤测试](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/test/Polygon_mesh_processing/self_intersection_triangle_soup_test.cpp)：清洁模型、穿插、共面重合、单退化面 | 是否相交及原始面索引对，包括官方 `(i,i)` 的退化语义。 |
| `autorefine` | [官方 snap-rounding 用例表](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_snap_rounding.cmd)；另测同一输入的迭代预算失败 | 全部 37 项的官方顶点与面数量、无相交、欧拉量、边邻接、面积、重心、包围盒；小网格额外比较表面见证点误差。低预算失败不能发布部分结果。 |
| `clip_mesh_plane` | [官方平面裁剪用例](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_pmp_clip.cpp)：闭合立方体和大开口立方体 | 保留半空间、封闭/开放边界、组件、面积及实体体积；另测非法法线或开放网格封口的拒绝，不把 Python 附加约束误当上游行为。 |
| `remesh_tetrahedra` | [官方 sphere.mesh](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/test/Tetrahedral_remeshing/data/sphere.mesh)；两边显式采用同一目标边长、迭代数和锁边界设置 | 正向非重复单元、连接性、边界闭合、材料、锁定边界几何和体积。 |
| `tetrahedralize_closed_surface` | [官方 Mesh_3 sphere.off](https://github.com/CGAL/cgal/blob/v6.2.1/Mesh_3/test/Mesh_3/data/sphere.off)，两边采用同一网格准则 | 正向性、单元连接性、边界朝向、体积和重心。不要求唯一的内部三角剖分或原生编号，也不验证 Python 专有的资源上限。 |

## 本轮修正

官方边接触夹具的并集无法表示为流形网格，C++ 原生返回失败。先前绑定丢掉该状态，误把它当成空网格；同一输入的交集确实是合法空集。现在二元布尔和链式布尔将失败抛为异常，合法空集仍返回空数组。

## 不包含

其他公开函数、未纳入的配置、特殊几何与业务数据不能靠本组推导为「结果一致」。Windows 和 Linux 要分别验收。已构造的边界/异常用例属于绑定契约，不伪称是官方夹具。
