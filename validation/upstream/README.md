# CGAL 官方数据同输入对照

这组测试对照 CGAL 6.2.1 的原始夹具，不等于迁移全部 C++ 官方测试，也不等于确认所有公开接口结果一致。每个测试把同一份输入交给独立编译的 CGAL C++ 程序和已安装的 `sindre_cgal`。

- 确定性数据（例如自交面索引）比较原始索引集合。
- 合法三角剖分或四面体排列不唯一时，比较体积、表面或边界、连通性、面来源等可检验量；不把顶点顺序当成正确性。
- 明确区分算法失败与合法空结果。契约不同的选项和未做原版对照的入口不算通过。
- 夹具使用锁定提交和逐文件 SHA256；不把上游数据复制进本项目 wheel。
- 本组不在普通 `tests/` 下，避免未准备依赖时产生假通过或跳过。专门流水线先运行完整安装包回归，再执行本组；夹具或 C++ 程序不存在会失败。

## 本地执行

在仓库根目录，在已安装待验收 wheel 的 Python 3.12 环境运行：

```sh
python validation/upstream/prepare.py /tmp/sindre-upstream
cmake -S validation/upstream -B /tmp/sindre-upstream/build -DPARITY_DEPS_DIR=/tmp/sindre-upstream/deps -DCMAKE_BUILD_TYPE=Release
cmake --build /tmp/sindre-upstream/build --config Release --parallel 1
SINDRE_CGAL_UPSTREAM_ROOT=/tmp/sindre-upstream/fixtures SINDRE_CGAL_PARITY_BIN=/tmp/sindre-upstream/build/bin python -m pytest -v validation/upstream/tests
```

Windows 使用 MSVC x64，在配置命令加 `-A x64` 并设置同两个环境变量；使用自己机器上的临时工作目录。原始用例、校验维度与限制见[测试台账](../../docs/upstream-result-parity.md)。
