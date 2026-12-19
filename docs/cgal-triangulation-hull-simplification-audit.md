# CGAL 6.2.1 三角剖分、凸包和曲面简化核对

基线 `5a1857eb06af01d54444cfd1a49f705ea8eea566`。核对所有 53 个相关 Python/C++ 源文件；以算法语义判断重复，不以同名函数是否存在判断。缺口只是候选，待全范围核对后依次实现。

| 官方包 | 已有入口与实现 | 去重后的缺口或边界 |
|---|---|---|
| [Triangulation_2](https://doc.cgal.org/latest/Triangulation_2/) | `triangulation.delaunay_triangulation`、`constrained_delaunay_triangulation`；后者的边界、孔和约束曲线最终走同一 CDT | 无权重三角剖分和现有 CDT 不再包一套。2D 加权 regular triangulation、不同输入域/点定位等独立能力待核对。XY 的 3D 坐标载体不等于任意平面投影。 |
| [Mesh_2](https://doc.cgal.org/latest/Mesh_2/) | `conforming_delaunay_triangulation` 已走 `make_conforming_Delaunay_2`；`refined_delaunay_mesh` 已走细化与可选 Lloyd 优化 | conforming Delaunay 与已有细化不重做。Gabriel 约束与独立 Lloyd 输入输出语义另核对；`min_angle` 当前没有传给原生形状阈值，优先修原入口，不能把它算成已支持，也不为此再加 Public API。 |
| [Triangulation_3](https://doc.cgal.org/latest/Triangulation_3/) | 未找到 `Delaunay_triangulation_3` / `Regular_triangulation_3` 的现有直接调用与 NumPy 四面体输出；Alpha Wrap 不提供内部剖分结果。 | 真正 3D Delaunay 四面体剖分和加权剖分；秩不足、重复点、原索引行为要定义。不要和约束三角剖分、体网格生成混称。 |
| [Convex_hull_2](https://doc.cgal.org/latest/Convex_hull_2/) | 未找到原生凸包入口。现有 Delaunay 或多边形边界输入不等于凸包。 | 首选单一 2D 凸包入口；不能仅因上游有多个实现就重复命名。上/下凸链与极点只有独立输出语义时纳入。 |
| [Convex_hull_3](https://doc.cgal.org/latest/Convex_hull_3/) | 未找到原生三维凸包或半空间交集入口。Alpha Wrap 返回可贴合凹形的外壳，不能计为凸包。 | 三维点凸包、低秩输入的结果合同、半空间交集。半空间输入与点集凸包不同，不互相替代。 |
| [Surface_mesh_simplification](https://doc.cgal.org/latest/Surface_mesh_simplification/) | 未发现 `edge_collapse` 及曲面简化入口。已有 `simplify_polyline`、`trimesh_remesh`、细分不能计为曲面简化。 | 单一曲面简化入口承载必要停止条件和约束；按边数、误差策略、边界保护属于参数，不拆成多个同义 API。 |

代码见 [Python 三角剖分](../src/sindre_cgal/triangulation.py) 和 [C++ 三角剖分](../src/native/triangulation/triangulation.cpp)。Mesh_2 现有 Python 调用把 `minangle` 固定为 0，当前 C++ 的 Mesh_2 criteria 也只使用 `max_length`，这是存在签名但没有生效的例子。
