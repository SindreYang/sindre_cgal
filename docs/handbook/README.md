# sindre-cgal 中文手册

**[下载离线手册（ZIP，约 205 KiB）](https://raw.githubusercontent.com/SindreYang/sindre_cgal/refs/heads/docs/zh-handbook/docs/handbook/sindre-cgal-zh.zip)** · [查看压缩包](sindre-cgal-zh.zip)

解压后，双击根目录的 `index.html`，即可在浏览器里搜索、看签名、读示例。无需安装 Python，也不用启动服务器。带 ↗ 的外部资料需要联网。

## 怎样查

| 你想做什么 | 输入什么 |
|---|---|
| 从任务找 Python 函数 | `补洞`、`自交`、`点云` |
| 从 CGAL 找绑定 | `isotropic_remeshing`、`AABB_tree` |
| 从 Python 查原生算法 | `meshing.trimesh_remesh`、`sindre_cgal.measure.mesh_area` |

点击 Python 名称查看签名，点击「示例」查看完整脚本。可以按直绑、组合、部分支持、辅助与类型筛选。

## 运行一个例子

在 CPython 3.12 环境中，从解压后的根目录执行：

```bash
python -m pip install --only-binary=sindre-cgal sindre-cgal==1.0.1
python docs/examples/mesh/example_measure.py
```

这个例子验证直角三角形的面积为 `0.5`。压缩包提供 104 个模块示例与相关许可，不包含安装包或模型数据。

## 适用范围

手册对照 [CGAL 6.2.1](https://doc.cgal.org/6.2.1/Manual/packages.html) 与 [sindre-cgal 源码 54d2c13](https://github.com/SindreYang/sindre_cgal/tree/54d2c13a214210874ddbf8e157a1f3bd918b4d92)。280 个 Python 公开入口中，224 个有对应的原生算法或数据结构，另有 56 个类型、别名及项目辅助入口。这不是全部 CGAL 算法的覆盖率。

104 个示例已在 Linux x86_64、CPython 3.12 和 1.0.1 发行包上逐个运行。手册还列出源码中晚于该发行包的接口，使用时请核对本机版本。

ZIP SHA-256：`c1b48816f40c5954a6b1d5951ec93a1adbada33fc90f16cff7ffbdb8778c57f1`
