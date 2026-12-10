# Kinetic Space Partition 隔离实验

本地构建参数（Python 3.12）：

    python -m pip install . -Ccmake.define.SINDRE_CGAL_ENABLE_EXPERIMENTAL_KINETIC_PARTITION=ON

默认关闭；不纳入正式回归、wheel 发布或稳定覆盖率。调用 compas_cgal.kinetic_partition.partition_planar_patches。接口使用原生 CGAL 6.2.1 Kinetic_space_partition_3，非表面重建，不暴露底层实验扩展为公共入口。不引入外部 solver 依赖。Windows 尚未验收，GPL-3.0-or-later / CGAL 商业双许可适用。

## 已定位路径的局部防护

CGAL 6.2.1 的 KSP_3/Data_structure.h 在 add_face 返回空面后曾继续访问半边。实验模块仅在自己的构建目录生成固定 SHA256 的头文件覆盖，先校验官方原始文件字节，再在此处改为抛出专用异常。模块不修改共享 CGAL 依赖；其他目标看不到覆盖版本。上游版本或文件变动时构建失败，须重新审查，不会自动套用。

已部分构建的原生状态不再使用，调用者收到 KineticPartitionInvalidTopology，不返回部分数据。其余崩溃/异常仍由限时独立进程隔离。此次验证使用原生正常样本和注入错误协议，不运行历史崩溃几何。不声称已修补其他原生错误，也不宣告实验模式可以用于生产。此改动建议以后按上游正式缺陷修复处理。

## 运行与验算

计算在有限时间的 Python 子进程，进程崩溃、非零退出或超过时限均不返回几何。超时抛出 KineticPartitionTimeout，终止后回收进程。临时目录隔离 CGAL 错误诊断文件，Linux 禁用子进程 core dump。默认 30s，给定范围 (0,600]，预算包括子进程计算与验算，不含有限输入序列化或操作系统等待启动进程。没有原生内存硬限制，不能作沙箱安全承诺。

输入、输出数量有显式上限。成功返回前使用实际 float64 输出逐面检查索引、平面性、凸转向、内外邻接、边界盒类别；逐单元验算闭合、边方向、Euler 特征数、独立体积及总盒体积。不是任意退化输入的正确性保证，也不承诺全局几何自交证明或生产容错。

## 稳定范围限制

这只是已测样本范围的隔离选用，不计入稳定包覆盖。发布前仍须在 Windows x64 / Python 3.12 验证同一版头覆盖及异常类型，并扩大普通有效平面组、相近/重叠/共边平面和边界退化的覆盖。从上游更新时重审原生错误路径、输出几何以及所有线程/进程取消条件；优先采用上游正式修复，移除局部覆盖。没有做生产支持或普适数学正确性承诺。

在隔离安装目录运行专项：启用组用 `python -m pytest tests_optional/test_kinetic_space_partition.py -k 'not disabled_backend'`，默认关闭组单独运行 `-k disabled_backend`；不要把缺少原生后端的跳过当成通过。Linux CPython 3.12 实验组 26 项；官方四平面片样本的两个传播参数均独立通过单元闭合及总体积检查。
