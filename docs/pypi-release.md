# PyPI 发布

`sindre-cgal` 是 PyPI 发行名，Python 导入名是 `sindre_cgal`。只发布经过 CPython 3.12 验收的 Windows x64 与 Linux x86_64 wheel。

- PyPI Trusted Publisher：Owner `SindreYang`，仓库 `sindre_cgal`，工作流文件 `publish-pypi.yml`，环境 `pypi`。使用 OIDC，不需要仓库 API Token。
- 推送到正式发布分支必须完成两个平台的干净安装、普通回归和官方同输入对照。发布任务核对二进制、许可证、源码及 SHA256；失败不发布。
- GitHub Release 只附两枚 wheel 和一份包含项目源码与锁定依赖的对应源码包。普通 sdist 不重复附上；SHA256 直接写进发布说明。
- 验证 GitHub Release 后，才把同两枚 wheel 推送到 PyPI。若仅 PyPI 权限失败，修正 Trusted Publisher 后只重跑失败任务，不覆盖现有资产。

参考 [PyPI 官方说明](https://docs.pypi.org/trusted-publishers/using-a-publisher/)。
