# PyPI 首发

目标：`sindre-cgal 1.0.0`，只发布 Python 3.12 验收过的 Windows x64 和 Linux x86_64 wheel。PyPI 将下划线和连字符视作同一发行名，安装命令使用连字符，Python 导入使用下划线。

1. 在 [PyPI 账户的 Publishing 页面](https://pypi.org/manage/account/publishing/) 添加 GitHub Pending Trusted Publisher：项目 `sindre-cgal`、Owner `SindreYang`、仓库 `sindre_cgal`、工作流文件 `publish-pypi.yml`、环境 `pypi`。无需 API Token。若项目已存在，则由项目所有者在该项目设置里添加相同配置。
2. 推送到 `feat/pypi-1.0.0` 只做验收：两个 wheel 分别干净安装、运行完整回归，核对元数据和许可证，生成精确对应源码，并验证 SHA256。不会发布。
3. 仅在验收通过和可信发布者配置完成后，将相同候选提交推进到 `releases/pypi-v1.0.0`。流程重新验收，并先确认 `v1.0.0` GitHub Release 的源码及校验文件已公开，再通过 OIDC 发布两枚 wheel。应限制谁能写入该分支，并在 GitHub 的 `pypi` 环境配置发布保护。
4. 发布后验证 PyPI 文件与通过验收的 wheel SHA256 一致，再从 PyPI 独立安装。若 GitHub Release 已成功而 PyPI 权限失败，修正 Trusted Publisher 后只重跑失败的 PyPI job；不要覆盖已发布的 GitHub 资产。

参考：[PyPI Trusted Publishing 官方配置](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/)。
