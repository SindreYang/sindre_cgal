# sindre-cgal

用 NumPy 数组处理 2D 和 3D 几何。检查 STL 网格有没有自相交、计算两个模型的交集，或从点云重建表面，不用写 C++。

**[在线中文手册](https://github.com/SindreYang/sindre_cgal/blob/main/docs/handbook/index.md)** · [CGAL C++ ↔ Python 对照表](https://github.com/SindreYang/sindre_cgal/blob/main/docs/handbook/crosswalk.md) · [按模块运行示例](https://github.com/SindreYang/sindre_cgal/blob/main/docs/handbook/examples.md)

**CGAL 6.2.1 包级覆盖率：91.1%（112/123）。** 每个计入的包至少有一个原生算法可用 Python 调用；不代表覆盖这些包的全部算法。统计范围不含显示模块。[查看覆盖明细](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/cgal-binding-package-count.md)

| 你想做什么 | 从这里开始 |
| --- | --- |
| 找出网格中相互穿插的三角面 | [网格检查与修复](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/api/reference.md#sindre_cgal-repair) |
| 求两个封闭模型的并集、交集或差集 | [网格布尔运算](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/api/reference.md#sindre_cgal-booleans) |
| 从点云生成表面，或估计法线 | [点云与表面重建](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/api/reference.md#sindre_cgal-reconstruction) |
| 对点或多边形做三角剖分 | [三角剖分](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/api/reference.md#sindre_cgal-triangulation) |

需要并行处理多份网格，或让单个原生任务崩溃不影响 Python 主进程？见[进程隔离](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/process-isolation.md)。

## 安装

使用 Windows x64 或 Linux x86_64 上的 CPython 3.12：

```sh
python -m pip install sindre-cgal
```

安装名用连字符 `sindre-cgal`，Python 导入名用下划线 `sindre_cgal`。

## 示例：检查两个三角面是否相交

```python
import numpy as np

from sindre_cgal.repair import get_self_intersections

vertices = np.array([
    [0, 0, 0], [2, 0, 0], [0, 2, 0],
    [0.5, 0.5, -1], [0.5, 0.5, 1], [0.5, 1, 1],
], dtype=np.float64)
faces = np.array([[0, 1, 2], [3, 4, 5]], dtype=np.int32)

pairs = get_self_intersections(vertices, faces)
print(len(pairs))  # 1：第 0 和第 1 个三角面相交
```

顶点数组的形状是 `(N, 3)`，面索引数组是 `(M, 3)`，索引从 0 开始。检查结果不改动网格，返回的是原始面编号。开放网格可以用来检查自相交，但实体布尔运算需要满足闭合等输入条件。

**[找 API](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/api/index.md)** · **[看更多示例](https://github.com/SindreYang/sindre_cgal/blob/main/docs/handbook/examples.md)** · **[发行版本](https://github.com/SindreYang/sindre_cgal/releases)**

基于 [COMPAS CGAL](https://github.com/compas-dev/compas_cgal) 和 CGAL；许可及署名随发行包提供。

[本版对应源码、构建说明与第三方许可](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/github-release.md)
