# CORE 平方根内核曲面测地距离（待 Linux 合包验收）

显式导入 `from sindre_cgal.geodesics_exact_sqrt import get_exact_sqrt_geodesic_distances`。输入沿用 NumPy 顶点、面和行号。支持一次源集合到顶点子集，或省略目标计算所有顶点。上限 4096 顶点、8192 面、64 源。不可达返回 inf；可选源序号是传入列表中的首次位置。

实现实例化 CGAL `Surface_mesh_shortest_path_traits<Exact_predicates_exact_constructions_kernel_with_sqrt, Surface_mesh<Kernel::Point_3>>`，C++ 静态断言标量为 CORE::Expr 并具精确根号。上游鞍点的角度计算仍有浮点转换；Python 返回值也为 float64。不声称全部谓词和输出精确。默认 EPICK API 不变。
