# sindre_cgal Python API

本页对应当前源码。稳定版本及各平台的支持范围，请查看对应的 [发行说明](https://github.com/SindreYang/sindre_cgal/releases)。

- [CGAL C++ ↔ Python 双向查询](../handbook/crosswalk.md) · [134 个模块示例](../handbook/examples.md) · [公开转出与原生类方法](../handbook/wheel-exports.md)
- [完整模块、函数和类签名](reference.md) · [进程隔离与并行](../process-isolation.md)
- [几何进阶示例](advanced-geometry.md)
- [CGAL 包与 Python 接口映射](../stable-cgal-coverage.md)
- [示例](../examples/) · [安装和构建](../installation.md)

| 需求 | 模块 |
| --- | --- |
| 三角网格布尔、相交、修复 | [booleans](sindre_cgal.booleans.md)、[intersections](sindre_cgal.intersections.md)、[repair](reference.md#sindre_cgal-repair) |
| 测量、细分、重网格 | [measure](sindre_cgal.measure.md)、[subdivision](sindre_cgal.subdivision.md)、[meshing](sindre_cgal.meshing.md) |
| 测地距离、投影 | [geodesics](sindre_cgal.geodesics.md)、[projection](sindre_cgal.projection.md) |
| 点云外壳和曲面重建 | [alpha_wrapping](reference.md#sindre_cgal-alpha_wrapping)、[reconstruction](sindre_cgal.reconstruction.md) |
| 剖分和体网格 | [triangulation](sindre_cgal.triangulation.md)、[constrained_tetrahedralization](reference.md#sindre_cgal-constrained_tetrahedralization)、[volume_meshing](reference.md#sindre_cgal-volume_meshing) |
| 多边形偏移、骨架 | [straight_skeleton_2](sindre_cgal.straight_skeleton_2.md)、[skeletonization](sindre_cgal.skeletonization.md) |

通常用 `(vertices, faces)` 传三角网格：坐标为形状 `(N, 3)` 的 NumPy 浮点数组，面为形状 `(M, 3)` 的整数索引数组，从 0 起算。不同算子对水密、朝向、自相交及退化输入的约束不同，请以对应接口文档为准。二维算法、点云与体网格的输入形状以各自签名和说明为准。
