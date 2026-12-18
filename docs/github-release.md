# sindre-cgal v1.1.0：对应源码与构建说明

适用于本版本的两个 CPython 3.12 安装包：Windows x64 与 manylinux x86_64。不包含 macOS。
两枚 wheel 和本说明一一对应。可在现有公开 GitHub 仓库中找到精确的构建输入，不需要账户、
额外付费或下载 wheel。本版本不另上传 sdist、对应源码包或校验清单作为 Release 附件。

**固定源码入口**：
[本版构建说明](https://github.com/SindreYang/sindre_cgal/blob/v1.1.0/docs/github-release.md) ·
[本版项目源码](https://github.com/SindreYang/sindre_cgal/tree/v1.1.0) ·
[本版源码归档](https://github.com/SindreYang/sindre_cgal/archive/refs/tags/v1.1.0.tar.gz)

将标签解析到的完整 Git 提交与 [该版 Release 说明](https://github.com/SindreYang/sindre_cgal/releases/tag/v1.1.0)
中的已验收提交比对；不要用会移动的 main 替代。Release 说明记载准确提交，不在该提交自己的文件内
循环写入它自身的 SHA。

## 对应源码

公开项目源码包含 Python/C++ 绑定、CMake、编译脚本、接口定义、测试和许可证。CGAL 的原始头
加上项目里的八个生成脚本共同给出构建时采用的修改形式：Frechet 邻域、Minkowski 距离、四面体
重网格、流线、小类分类训练、平面 Nef、球面 Nef 和二维线段区域增长。具体文件由
CMakeLists.txt 的 add_pinned_cgal_overlay 目标列出。它们校验原始头 SHA256，随后仅在各自目标的
构建目录生成覆盖头。无需下载另一套人工修改的头文件；不使用 CMake 构建目录作源码入口。

须使用下列**原始源码归档**，不要用同名 GitHub 自动快照替代；完整字节的 SHA256 位于本页和
tools/release_assets.py，构建锁由 CMakeLists.txt / pyproject.toml 实际消费。

| 源码 | 精确匿名下载 | SHA256 |
|---|---|---|
| CGAL 6.2.1 | [CGAL-6.2.1.zip](https://github.com/CGAL/cgal/releases/download/v6.2.1/CGAL-6.2.1.zip) | eebd737d9b7f0199647ba5c1f9f6c7a3d0651aacef9c2fd4dedc52da6c25edbe |
| Boost 1.82.0 | [boost_1_82_0.tar.gz](https://archives.boost.io/release/1.82.0/source/boost_1_82_0.tar.gz) | 66a469b6e608a51f8347236f4912e27dc5c60c60d7d53ae9bfe4683316c6f04c |
| Eigen 3.4.0 | [eigen-3.4.0.tar.gz](https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz) | 8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72 |
| nanobind 3.1.0 | [nanobind-3.1.0.tar.gz](https://files.pythonhosted.org/packages/c7/1f/e28fae715401e8f57400e72aeaff4fde12046d31828164f34f61f0816da8/nanobind-3.1.0.tar.gz) | 6661e3dc1434d78781ccf7913442d90361dab395c3424efadb63bbb6ddea7ea3 |

nanobind 由绑定静态编入，须提供与实际构建一致的源码。CGAL 某些组件适用 GPLv3 或更新版本，
另有 LGPL 与个别其他通知；本发行不主张 CGAL 商业许可，也不应标成纯 LGPL。保留项目
LICENSE、licenses/NOTICE.txt、CGAL/GPL/LGPL 许可正文及第三方版权/许可说明。这些文字须随
wheel，不只以网页链接代替。NumPy、COMPAS 由 wheel 声明为运行依赖，不编入这两枚 wheel；如
打包工具新增随附 DLL/共享库，先核该二进制及其对应源码、许可，再发。

## 从源码构建

1. 从上述固定标签检出项目，校对 Release 说明记录的已验收完整提交。使用 64 位 CPython 3.12。
2. 在临时目录运行项目的 validation/upstream/prepare.py，匿名下载并核对前三个源码归档以及
   50 个原版参考夹具。按最终验收使用的 tools/final_release_gate.py 的 stage 子命令验证并放置
   external/cgal-6.2.1、external/boost、external/eigen 与已核哈希的 nanobind 源码归档。
3. 在干净的构建解释器中，使用本项目锁定的 scikit-build-core 1.1.2；用日志记录具体编译器、
   工具链镜像、CMake/Ninja 版本。验收入口的 before-build 子命令由已校验的 nanobind 源码归档
   本地安装，不换用预编译依赖包。Windows 使用 MSVC x64，Linux 用 cibuildwheel 2.23.1 和
   项目预设的 manylinux_2_28 x86_64 环境。
4. 使用版本化工作流的命令构建，一台平台只编一个 wheel。分别在干净 CPython 3.12 中安装，
   检查 pip 依赖和导入来自 wheel；完整项目测试 3390 条、与六个独立原版 CGAL 参考程序同输入
   对照 85 条，须全部通过且无跳过；记录官方输入和源码摘要、两枚 wheel SHA256。该工程目标
   是可从对应源码重建并通过测试；不把不同主机的 ZIP 时间戳或编译器导致的字节差异宣称为
   已实现跨主机的逐字节可重现。发布时则必须使用验收那一轮已记录 SHA256 的精确 wheel。

## 发布页与可用性维护

GitHub Release 说明、PyPI 每版说明/Source 元数据、wheel 的 NOTICE 都应明确指向本页的固定标签；
Release 说明及每版说明要贴近该版的 wheel 下载入口。不要把短期、需登录的 CI 工件当作源码
公开入口。下载原始源码应免费、无需账号且可与 wheel 同等便利地获取；任一固定链接或内容失效
就暂停新分发，并在本项目允许的方式内补足源访问。该安排按 GPLv3 §1、§6(d) 作为工程执行
条件，不能把单一浮动仓库链接或哈希值等同于已提供对应源码。
