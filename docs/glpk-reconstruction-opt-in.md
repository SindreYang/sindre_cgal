# GLPK 多边形重建（可选本地构建）

此功能默认关闭。普通 wheel 不包含 GLPK，也不自动查找或下载它。此试验模块不属于公开二进制发布；需另行审核授权和对应源码方案。reconstruct_polygonal_surface() 接收已标为平面簇的点云，调用 CGAL 6.2.1 的真实多边形重建和 GLPK 混合整数求解。输出为求解器选择的闭合多边形面，不是候选面。

## 固定来源

下载 [GNU GLPK 5.0 原始源码](https://ftp.gnu.org/gnu/glpk/glpk-5.0.tar.gz)。校验 SHA256：4a1013eebb50f728fc601bdd833b0b2870333c3b3e5a816eeba921d95bec6f15。该值与 [Debian source manifest](https://deb.debian.org/debian/pool/main/g/glpk/glpk_5.0-1.dsc) 一致。只接受 GLPK 5.0 的头文件与求解库。

### Linux x64

在目标工具链中解压编译：

    echo '4a1013eebb50f728fc601bdd833b0b2870333c3b3e5a816eeba921d95bec6f15  glpk-5.0.tar.gz' | sha256sum -c -
    tar xf glpk-5.0.tar.gz
    cd glpk-5.0
    CFLAGS="-O2 -fPIC" ./configure --disable-shared --enable-static --prefix="$PWD/install"
    make -j2
    make check
    make install

把绝对的头文件目录（含 glpk.h）和原生 libglpk.a 显式传给 CGAL 构建。若获准构建 manylinux_2_28 发行物，须在同一 manylinux 基线重建静态库，不能复制宿主机编译物。

### Windows x64 / VS 2022

在 x64 Native Tools Command Prompt for VS 2022 中核验 GNU 源码哈希（PowerShell Get-FileHash -Algorithm SHA256 glpk-5.0.tar.gz），解压，在 glpk-5.0/w64 执行：

    copy /Y config_VC config.h
    set CL=
    set _CL_=/MD
    nmake /f makefile_VC glpk.lib
    nmake /f makefile_VC check
    set _CL_=

使用与扩展相同的 Release CRT（/MD），只链接由原生静态 makefile_VC 生成的 w64/glpk.lib，不得使用 makefile_VC_DLL 的 DLL 导入库。头文件目录为 glpk-5.0/src。用没装 GLPK 的 CPython 3.12 环境安装本地生成的 wheel，用 dumpbin /DEPENDENTS 确认无需 GLPK DLL 并运行真实重建。已在 [Windows Server 2025 x64 / CPython 3.12.10](https://github.com/SindreYang/sindre_cgal/actions/runs/48470855650/job/148894393198) 实测单模块：MSVC x64 /MD 静态归档运行独立整数求解（松弛最优 1.5，整数最优 1.0）；隔离目录的原生 .pyd 无 GLPK/GMP 等外部 DLL 依赖，19 项回归通过、0 跳过。Linux x64 CPython 3.12 隔离目录同为 19 项通过。此证据不等同于可选 wheel 安装或发行验收。

### 构建选项

通过 scikit-build-core 本地构建，在 CPython 3.12 环境指定以下选项（按一整行输入）：

    python -m pip install . -Ccmake.define.SINDRE_CGAL_ENABLE_GLPK_RECONSTRUCTION=ON -Ccmake.define.SINDRE_CGAL_GLPK_INCLUDE_DIR=/absolute/glpk/include -Ccmake.define.SINDRE_CGAL_GLPK_STATIC_LIBRARY=/absolute/glpk/lib/libglpk.a

Windows 替换为对应绝对路径，选项名不变。默认关闭时不查找 GLPK，不生成该原生模块。输入有效但缺少原生模块时抛出 ImportError。使用本地安装后的环境运行 `python -m pytest tests_optional/test_polygonal_reconstruction.py`；须确认带后端的所有用例均运行，不把无后端的跳过视为通过。

## 期限和输出

timeout_seconds 默认 60 秒，最大 600 秒。限额包含隔离进程内的候选生成和 MIP 求解；到期杀掉并回收整个过程，抛出 PolygonalReconstructionTimeout。只接受以成功状态退出且完整写入的结果，空、未闭合或原生进程失败时不返回几何。输入量有显式上限，启动进程的操作系统等待和输入序列化不在进程预算内。此设置不限制内存，用于生产时由运行环境另行配置进程内存限额。

## 许可证

[GNU GLPK](https://www.gnu.org/software/glpk/) 是 GPL-3.0-or-later，CGAL 本重建包为 GPL-3.0-or-later 或商业许可；CGAL GLPK 适配头为 LGPL-3.0-or-later 或商业许可。静态链接不能免除 GLPK 的分发义务，分发前需单独核对组合许可、对应源码及构建脚本、版权和 notices 方案。可选本地构建不代表获准公开分发。
