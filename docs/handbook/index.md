# sindre-cgal 中文使用手册

**适用版本：sindre-cgal 1.1.0，CGAL 6.2.1。** 这是算法库的在线手册，无需下载文档。在 Windows x64 或 Linux x86_64 上使用 CPython 3.12：

```bash
python -m pip install --only-binary=sindre-cgal sindre-cgal==1.1.0
```

| 我想…… | 从这里开始 |
| --- | --- |
| 知道 CGAL C++ 名称，找 Python 怎么调；或者从 Python 反查 CGAL | [CGAL ↔ Python 对照表](crosswalk.md)，页内可搜 `AABB_tree`、`trimesh_remesh` 或「补洞」 |
| 看可以复制运行的完整代码 | [134 个按模块归类的示例](examples.md)，每个都有预期结果检查 |
| 看函数参数、类方法和默认值 | [Python API 签名](../api/reference.md) · [公开转出与原生类方法](wheel-exports.md) |
| 将长任务分进程运行，防止一个原生任务崩溃带走主进程 | [进程隔离与并行](../process-isolation.md) |

## 用手头的输入选第一步

- **三角网格（顶点和面）：** 可先[找自相交面](../examples/mesh/example_repair.py)，或[找边界、补指定孔](../examples/mesh/example_mesh_hole_filling.py)。补洞、去自交和水密性检查不是同一个操作。
- **点云：** 看[点云与重建示例](examples.md#group-points)。例如[减小点云密度并保留原始点位](../examples/points/example_reconstruction.py)；不要把没有拓扑的点集当作三角网格传入。
- **二维多边形：** [含孔多边形的内外判断](../examples/planar/example_planar_sets.py)展示外环、孔环及边界点的输入方式。
- **重复空间查询：** [空间查询示例](examples.md#group-spatial)。先区分需要任意命中、全部命中，还是沿射线最近命中；三者不能互换。

通常用浮点 `(N, 3)` 顶点坐标和整数 `(M, 3)` 面索引；面号从 0 起算。开放网格可以做部分查询，但实体布尔等运算有更严格的前置条件。请以具体函数的参数说明为准。

## 版本与覆盖

[1.1.0 正式发行记录](https://github.com/SindreYang/sindre_cgal/releases/tag/v1.1.0) · [PyPI 安装包](https://pypi.org/project/sindre-cgal/1.1.0/) · [CGAL 6.2.1 官方手册](https://doc.cgal.org/6.2.1/Manual/packages.html)

[包级覆盖表](../cgal-binding-package-count.md)统计每个官方包是否有绑定。本手册的对照行、示例数、集成清单的功能模式数是三种不同口径，都不等于 CGAL 全部算法或重载的覆盖率。
