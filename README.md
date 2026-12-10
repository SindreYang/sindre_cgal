# sindre_cgal

面向 NumPy 的 CGAL 几何算法库。基于 [COMPAS CGAL](https://github.com/compas-dev/compas_cgal) 扩展，并保留上游作者署名和许可。

## 安装

支持 Windows x64、Linux x86_64，验收环境是 CPython 3.12。PyPI 首个版本为 `1.0.0`；发布后使用：

```sh
python -m pip install "sindre-cgal==1.0.0"
```

PyPI 发行名是 `sindre-cgal`，Python 导入名是 `sindre_cgal`。从旧版本迁移时，将代码中的 `compas_cgal` 导入改为 `sindre_cgal`；本项目不覆盖上游包。

## 快速开始

```python
import numpy as np

from sindre_cgal.measure import mesh_area

vertices = np.array([[0, 0, 0], [2, 0, 0], [0, 3, 0]], dtype=np.float64)
faces = np.array([[0, 1, 2]], dtype=np.int32)
print(mesh_area((vertices, faces)))  # 3.0
```

## 文档

- [Python API 总览](docs/api/index.md) · [完整函数和类签名](docs/api/reference.md)
- [示例](docs/examples/) · [安装与源码构建](docs/installation.md)
- [CGAL 功能覆盖台账](docs/stable-cgal-coverage.md) · [CGAL 上游对照回归](docs/upstream-regression-audit.md)
- [PyPI 发布流程](docs/pypi-release.md) · [开发及验收规范](AGENTS.md)

库提供三角网格布尔、修复、测量、空间查询、剖分、多边形、点云和重建等算法。算法的输入精度与拓扑要求请查对应 API。发行包包含适用许可证和第三方说明；同版本的 [GitHub Releases](https://github.com/SindreYang/sindre_cgal/releases) 提供对应源码及校验值。
