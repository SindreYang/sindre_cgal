# GitHub Release 构建与对应源码

范围：112 个经确认的 CGAL 6.2.1 Python 算法包，Windows x64 与 Linux x86_64，
验收解释器为 CPython 3.12。Kinetic 两个包和 GLPK 多边形重建不随交付；
不发布 macOS、PyPI 或任何实验构建。

源代码资产包括项目 sdist 和对应源码包。后者的 BUILD-SOURCE.txt 标明准确提交、
依赖文件名与 SHA256。先核对 SHA256SUMS.txt，再解开对应源码包和项目 sdist。
在项目目录下创建 external，将原始 CGAL-6.2.1.zip 解包的 CGAL-6.2.1 目录置于
external/cgal-6.2.1，将 Boost 1.82.0、Eigen 3.4.0 原始目录分别解包至
external/boost 和 external/eigen，使 include/CGAL/version.h、
boost/version.hpp 与 Eigen/Core 可见。各依赖的原始版权与许可在其源码包中，
wheel 附带相应许可文本和说明。请保留这些文件。

使用 Python 3.12、项目 pyproject.toml 指定的构建依赖、CMake 和 C++20 编译器。
可用对应源码中的 nanobind-3.1.0.tar.gz 本地安装 nanobind，然后执行：

    python -m pip install scikit-build-core==1.1.2 cmake ninja
    python -m pip wheel --no-build-isolation --no-deps . -w wheelhouse

复现发布的 manylinux 兼容轮子时，按 pyproject.toml 和 GitHub Actions 的
cibuildwheel 2.23.1 / manylinux_2_28 环境构建；Windows 使用 MSVC x64。
从新环境安装所得 wheel，执行 pip check，并从发布标签的仓库检出目录完整运行 pytest。
既有仓库数据样本只供检出目录中的回归使用，不重复打包进 sdist、wheel 或对应源码资产。
以上普通 wheel 源码不需要任何 GLPK、Kinetic 或 macOS 依赖。

GitHub 发布流程先完成两个平台的独立安装与完整回归，在同一提交上构建源码资产，
然后核对两枚 wheel、源码、对应源码包及 SHA256。仅在草稿 Release 的五个资产
名称、大小和摘要逐一相符后公开。流程不覆盖已有标签或 Release，不调用 PyPI。
v0.9.5 也明确排除在旧的标签发布流程之外。
