# CGAL 6.2.1：首批算法与模式证据

基线：`2cba97ff65356e8f73c693cbe470dc0584c87203`。这是已核对的子集，不是包级审计完成声明。测试文件仅代表现有用例；旧版或单平台结果不记为本轮双平台验收。原台账 ID 作为分组引用，不单独计入算法/模式分母。依赖和许可随独立实现 PR 核对（下列核心组件以各固定版本 PackageDescription 为准），不改变发行范围。

## 曲面重网格、平滑和简化

证据：[CGAL PMP_Remeshing](https://github.com/CGAL/cgal/tree/v6.2.1/PMP_Remeshing)、[CGAL Surface_mesh_simplification](https://github.com/CGAL/cgal/tree/v6.2.1/Surface_mesh_simplification)、[meshing.cpp](../src/meshing.cpp)、[mesh_angle_smoothing.cpp](../src/mesh_angle_smoothing.cpp)、[surface_simplification.cpp](../src/surface_simplification.cpp)、[简化回归](../tests/test_surface_simplification.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| REM-ISOTROPIC | REM-01 | `trimesh_remesh` 直接调用原生固定边长，全网格；现有边界/锐边约束不是任意指定边 | 已实现待验 |
| REM-ISOTROPIC | REM-02 | 原生曲率自适应尺寸场由 [#6](https://github.com/SindreYang/sindre_cgal/pull/6) 独立实现；不再开重复实现 | [#6](https://github.com/SindreYang/sindre_cgal/pull/6) 已合并至 `0ff0fec`；[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49401560831/job/152052792347)／[manylinux](https://github.com/SindreYang/sindre_cgal/actions/runs/49401560831/job/152052792163) CPython 3.12 安装轮包各 2,397 项通过（含 13 项重网格）；无新增同输入 C++ oracle |
| REM-ISOTROPIC | REM-03 / REM-04 | 任意面选区、显式受限边索引，原入口及 #6 不公开。应分别验选区边界与约束线保持 | 缺口候选；现入口确认未公开 |
| REM-ISOTROPIC | REM-08 / REM-09 | 约束边完全冻结/可重采样及不同约束操作；调用者提供面 patch 标签并随拓扑输出。现入口固定保护策略，仅返回 V/F | 缺口候选；现入口确认未公开 |
| REM-SPLIT-LONG | REM-07 | 指定边预拆分及目标尺寸；主 API 的重网格迭代内分边不等价 | 候选缺口 |
| REM-ACVD | REM-10 | ACVD 的均匀、自适应与 QEM 两类用途；目标顶点数不是严格计数承诺 | 候选缺口 |
| REM-DELAUNAY | REM-11 | Delaunay 表面重网格；体网格 Mesh_3 和内含 isotropic 的 dual 组合不等价 | 候选缺口 |
| REM-PLANAR | REM-12 | 自动精确共面、角度容差、调用者提供近共面 patch/corner 及输出面型；需跟踪面映射、输出类型与回退 | 候选缺口 |
| REM-REFINE | REM-13 | 指定区域 refine；补洞内 refine 只作用于新补面，不等价 | 候选缺口 |
| REM-FAIR | REM-14 | 指定顶点 fair、连续性和求解失败反馈；需核对 Eigen 合同 | 候选缺口 |
| REM-TANGENTIAL | REM-15 | 独立切向松弛；迭代内部松弛不是公开独立模式 | 候选缺口 |
| REM-SMOOTH-SHAPE | REM-16 | 隐式平均曲率流、时间步与选区；与角度/面积平滑不同 | 候选缺口 |
| REM-EXTRUDE | REM-17 | 开口面挤出，应区分平移与上下独立映射及侧壁 | 候选缺口 |
| REM-TRIANGULATE-MESH | REM-18 | 面级、区域与全网格三角化为同算法；原面追踪单列模式 | 候选缺口；有内部调用 |
| REM-TRIANGULATE-SOUP | REM-19 | 变长多边形 soup 批量三角化，不等价于二维 CDT 或面网格内部三角化 | 候选缺口 |
| REM-PERTURB | REM-20 | 指定顶点的可复现随机扰动；不是平滑 | 候选缺口；筛选适用合同 |
| REM-ANGLE-AREA | REM-ANGLE-01 | `smooth_mesh_angles` 全网格角度模式；固定不翻边并启用安全检查 | 已实现待验 |
| REM-ANGLE-AREA | REM-05 / REM-21 | 面积及角度+面积（需 Ceres）、局部选区、可选翻边与安全设置 | 候选缺口；现入口确认无这些选项 |
| SIM-EDGE-COLLAPSE | SIM-01 | `simplify_mesh` 原生 edge_collapse，Lindstrom–Turk、边界/任意受限边、固定法线过滤；预算用 `<=ceil(ratio*edges)`，与官方 `current/initial<ratio` 严格比较不同。达到约束极限时不保证预算 | 已实现待验；保留已有语义 |
| SIM-EDGE-COLLAPSE | SIM-STOP-EDGE-ABS / SIM-STOP-FACE-ABS / SIM-STOP-FACE-RATIO / SIM-STOP-EDGE-LENGTH / SIM-STOP-EDGE-RATIO-STRICT | [严格绝对边数](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/include/CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_count_stop_predicate.h#L23-L42)、[绝对面数](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/include/CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Face_count_stop_predicate.h#L24-L43)、[面比](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/include/CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Face_count_ratio_stop_predicate.h#L24-L46)、[候选边长](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/include/CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_length_stop_predicate.h#L20-L36)、[严格边比](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/include/CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_count_ratio_stop_predicate.h#L24-L44)语义不同 | 现有 SIM-01 只是 ceil 后含等边预算；[Draft #18](https://github.com/SindreYang/sindre_cgal/pull/18) `7773878` 用当前面数 `<=N` 作尽力目标，约束可能使目标无法达到，与原生严格 `<N` 有别；保留既有策略，14 项专项、语法通过，[原生轮包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49155157457) Windows／manylinux 独立轮包各 2,050 项通过（14 项新增） |
| SIM-EDGE-COLLAPSE | SIM-POLICY-LENGTH-MIDPOINT / SIM-POLICY-LT-WEIGHTS / SIM-QEM-PLANE / SIM-QEM-PLANE-PROB / SIM-QEM-TRIANGLE / SIM-QEM-TRIANGLE-PROB / SIM-QEM-PLANE-LINE | [长度排序＋中点](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/examples/Surface_mesh_simplification/edge_collapse_all_short_edges.cpp#L35-L47)与默认 LT 不同；[五种原生 QEM](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/test/Surface_mesh_simplification/edge_collapse_garland_heckbert_variations.cpp#L31-L35)；通用别名不另计 | 默认 LT 已有，权重未公开；长度停止要与长度排序搭配才能支撑「短边优先」 |
| SIM-EDGE-COLLAPSE | SIM-FILTER-POLYHEDRAL-ENVELOPE / SIM-FILTER-ENVELOPE-NORMAL / SIM-VISITOR-DIAGNOSTICS | [多面体包络及与法线过滤组合](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/test/Surface_mesh_simplification/test_edge_collapse_Envelope.cpp#L122-L143)、[可选访客回调](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_simplification/include/CGAL/Surface_mesh_simplification/edge_collapse.h#L63-L105) | 现有固定法线过滤不是 Hausdorff 上界，也不保证全局无自交；约束锐边可先查再传，不作为缺口 |

## 重建、体网格与体重网格

证据：[Advancing Front](https://github.com/CGAL/cgal/tree/v6.2.1/Advancing_front_surface_reconstruction)、[Scale Space](https://github.com/CGAL/cgal/tree/v6.2.1/Scale_space_reconstruction_3)、[Poisson](https://github.com/CGAL/cgal/tree/v6.2.1/Poisson_surface_reconstruction_3)、[Mesh_3](https://github.com/CGAL/cgal/tree/v6.2.1/Mesh_3)、[Tetrahedral_remeshing](https://github.com/CGAL/cgal/tree/v6.2.1/Tetrahedral_remeshing)、[重建入口](../src/sindre_cgal/reconstruction.py)、[体网格原生实现](../src/volume_meshing.cpp)、[多材料体网格](../src/labeled_volume_meshing.cpp)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| REC-AFR | REC-AFR-01 | 原生 advancing front，返回原始点索引面，公开 radius ratio/beta；[现有测试](../tests/test_reconstruction_advancing_front.py) | 已实现待验 |
| REC-SSC | REC-SSC-01 / REC-SSC-02 | Weighted PCA 平滑 + advancing front 或 alpha shape；后一模式支持 force_manifold，不等于水密保证。见 [scale_space.cpp](../src/scale_space.cpp) | 已实现待验 |
| REC-SSC | REC-SSC-03 / REC-SSC-04 | [Jet smoother 原生模式](https://github.com/CGAL/cgal/blob/v6.2.1/Scale_space_reconstruction_3/include/CGAL/Scale_space_reconstruction_3/Jet_smoother.h#L31-L90)及 alpha shape 的 shell/bubble/garbage 输出。通用点集 Jet 不等价于逐尺度重建状态 | REC-SSC-03 已提交 [Draft #22](https://github.com/SindreYang/sindre_cgal/pull/22) `0c36cbf`：逐尺度原生二次 Jet，保留原输入行和 PCA 默认；Jet 配 Alpha 需要显式正半径。固定 CGAL 6.2.1 C++20 语法与 Python AST 已核，[Windows/Linux 3.12 生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49174432413)真实运行：Linux 2,046 通过／3 失败，Windows 2,047 通过／2 失败。共同失败为噪声减弱断言和指定 Alpha 半径无三角；Linux 另有近平面保持断言失败。固定 CGAL 6.2.1 独立 C++ 已复现 r=2 启用流形过滤为空、关闭为 106 面，r=0.5 启用为 106 流形面；旧 PCA 轮包已实证原生建面列顺和局部三角形不固定。修订 `3e48422` 不改 C++ 或默认行为，改用严格拓扑／覆盖验收并保留空输出用例。[新精确轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49180796199) Linux／Windows x64 CPython 3.12 安装回归各 **2,051 项通过**（含 15 项 Jet 专项用例）。REC-SSC-04 仍未公开 |
| REC-POI | REC-POI-01 | 定向法线 → 原生 Delaunay 表面重建，检查 native false 和空结果；[现有测试](../tests/test_reconstruction_poisson_surface_reconstruction.py) | 已实现待验；不承诺水密 |
| REC-POI | REC-POI-02 | 隐式标量函数评估与求解器模式，当前只返回三角网格。固定版本 convenience header 存在组合拓扑命名参数调用，不能只传 Tag 就声称满足严格拓扑 | 候选缺口 |
| M3-GEN | M3-GEN-01 / M3-GEN-02 | 单封闭壳含锐特征、标量准则 / 规则网格多材料隐式域，均直接调用 make_mesh_3；[官方球体对照源码](../validation/upstream/tests/test_official_mesh3_parity.py) 不代表覆盖其他模式 | 已实现待验 |
| M3-GEN | M3-GEN-03 / M3-GEN-04 / M3-GEN-05 | 原生标签/灰度图像，任意隐式函数，多几何域/显式特征曲线及内部界面 | 候选缺口；上述已有入口不是通用合同 |
| M3-GEN | M3-GEN-06 | 空间变化准则、拓扑策略、仅生成表面。Poisson 内部 surface_only 不能算通用 Mesh_3 接口 | 候选缺口 |
| M3-REFINE | M3-REF-01 | 在已有 C3T3 和原域上 refine_mesh_3；tetrahedral remeshing 是另一算法 | 候选缺口 |
| M3-ODT / M3-LLOYD / M3-PERTURB / M3-EXUDE | M3-OPT-01 / M3-OPT-02 / M3-OPT-03 / M3-OPT-04 | 四种原生优化各有语义；现有体网格不公开控制，显式禁用 perturb/exude | 候选缺口 |
| TET-ISO | TET-ISO-01 / TET-ISO-FREEZE-BOUNDARY / TET-ISO-REMESH-BOUNDARY | [原生迭代与边界开关](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/include/CGAL/tetrahedral_remeshing.h#L98-L116)；当前固定目标尺寸，默认冻结体外边界与材料界面，布尔开启才重划 | 已绑定；[官方 sphere.mesh 同输入](../validation/upstream/tests/test_official_volume_parity.py#L66) 覆盖固定长度且冻结边界，不把它算作可变尺寸或全部边界模式对照 |
| TET-ISO | TET-ISO-ADAPTIVE | [按位置、维度和标记调用尺寸场](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/include/CGAL/tetrahedral_remeshing.h#L64-L94)，独立于表面自适应重网格 #6；[上游尺寸场用例](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/test/Tetrahedral_remeshing/test_mesh_and_remesh_with_sizing_field.cpp) | 确认缺口；固定标量不能等价 |
| TET-SELECT | TET-SELECT-CELLS | [单元选区映射](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/include/CGAL/tetrahedral_remeshing.h#L146-L155) 会随拓扑操作更新；重划选区表面可能改邻居。[上游单材料区用例](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/test/Tetrahedral_remeshing/test_tetrahedral_remeshing_of_one_subdomain.cpp) | 确认缺口；当前返回材料不等于输入时挑选材料区或单元 |
| TET-FEATURE | TET-KEEP-FACETS / TET-KEEP-EDGES / TET-KEEP-VERTICES | [约束映射](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/include/CGAL/tetrahedral_remeshing.h#L118-L144)：面／边可分裂或折叠、不可翻转，指定角点不可删除或移动；[原生特征用例](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/test/Tetrahedral_remeshing/test_tetrahedral_remeshing_with_features.cpp) | 边只由 [现有锐边策略](../src/tetrahedral_remeshing.cpp#L301) 自动生成，未接受指定输入边；面约束仍缺。顶点约束 [#19](https://github.com/SindreYang/sindre_cgal/pull/19) 已合并（`76b158f`），接受原顶点行号并保留指定坐标，不承诺输出编号。[Linux CPython 3.12 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49568047022) 2,472 项与[既有对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49568047056) 85 项通过；未新增固定顶点的 C++ 对照。 |
| TET-FEATURE | TET-SMOOTH-CONSTRAINED | [沿约束折线平滑](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/include/CGAL/tetrahedral_remeshing.h#L157-L172)，固定角点、冻结边界时无效，且可能降低最小二面角质量 | 确认缺口，不默认启用 顶点约束 [#19](https://github.com/SindreYang/sindre_cgal/pull/19) 已合并（`76b158f`），接受原顶点行号并保留指定坐标，不承诺输出编号。[Linux CPython 3.12 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49568047022) 2,472 项与[既有对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49568047056) 85 项通过；未新增固定顶点的 C++ 对照。 |
| TET-C3T3 | TET-C3T3-CONVERT / TET-C3T3-REMESH | [保留体网格生成器的特征转换](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/include/CGAL/tetrahedral_remeshing.h#L303-L345) 和 [直接消费已有 C3T3](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/include/CGAL/tetrahedral_remeshing.h#L441-L475)；[端到端官方用例](https://github.com/CGAL/cgal/blob/v6.2.1/Tetrahedral_remeshing/test/Tetrahedral_remeshing/test_mesh_and_remesh_polyhedron_with_features.cpp) | 当前从数组建立新三角剖分，无原生 C3T3 特征句柄保留；作为对象生命周期候选，不与普通数组入口重复 |

## 网格修复、布尔及裁剪

证据：[CGAL 补洞](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/triangulate_hole.h)、[CGAL Boolean/Corefinement](https://github.com/CGAL/cgal/tree/v6.2.1/PMP_Boolean_operations)、[补洞实现](../src/mesh_hole_filling.cpp)、[布尔实现](../src/booleans.cpp)、[官方布尔对照源码](../validation/upstream/tests/test_official_boolean_parity.py)。确认缺口前扫描了基线全部 275 个 Python/C++ 源文件；内部调用不算公开入口。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| REP-HOLE | REP-HOLE-TRI / REP-HOLE-REFINE | `fill_mesh_hole` 支持指定有序边界、CDT/3D Delaunay 及可选立方回退，`refine=True` 对补片原生细化，保留补片索引。见[测试](../tests/test_mesh_hole_filling.py) | 已实现待验 |
| REP-HOLE | REP-HOLE-FAIR / REP-HOLE-3D-OFF / REP-HOLE-DISTANCE | [补片 fairing](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/triangulate_hole.h#L525-L600)、[独立关闭 3D Delaunay 与 CDT 平面距离阈值](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/triangulate_hole.h#L121-L218)；现入口不公开。Fairing 只移动新插入顶点，原生连续度 C0–C2（默认 C1），返回值只报告平滑是否成功，不代表前序补洞失败。现有 [补洞包装](../src/mesh_hole_filling.cpp) 强制打开 3D Delaunay，未设置 CDT 距离阈值。仅立方路径是选项组合，不另计模式 | 可选平面距离阈值由 [#57](https://github.com/SindreYang/sindre_cgal/pull/57) 合入 `16b88b2`，保持默认回退和边界约束；[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49465640121/job/152273419643)／[manylinux](https://github.com/SindreYang/sindre_cgal/actions/runs/49465640121/job/152273419664) CPython 3.12 安装包各通过 2,423 项，合入树一致，无独立同输入新对照。3D 开关由 [Draft #60](https://github.com/SindreYang/sindre_cgal/pull/60) `4b3f907` 提交，保持默认，原提交 [双平台验收](https://github.com/SindreYang/sindre_cgal/actions/runs/49494374401)通过；组合树 `6970b65` Windows/Linux 安装包各 2,454 项通过，与 #61 一并以同一树合入 `4c24e06`；[#62](https://github.com/SindreYang/sindre_cgal/pull/62) 新增独立 `fill_and_fair_mesh_hole`，仅调整细化新增顶点，支持 C0–C2，分开报告无新顶点／求解失败／成功。复用仓库已有 Eigen；保留原入口。`d86f824` 修正纯导入排序后，[manylinux 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49544258496/job/152541488841) 通过 2,459 项；[Windows 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49544258496/job/152541488923) 同为 2,459 项，原树合入 `a61551d`。独立 CGAL 6.2.1 C++/Eigen 3.4.0：弯曲管口细化后 21 个新点，C0/C1/C2 均成功且原 80 点不动。该原生结果用于验证行为，未做安装包逐点等价对照 |
| REP-HOLE-POLYLINE | REP-HOLE-POINTS | [无承载网格的有序点列补面](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/triangulate_hole.h#L640-L669)，不等价于指定网格边界。只输出引用原边界的面索引；重复首点可省略。官方示例含自交折线，不能作为简单边界几何质量验收 | 已提交 [Draft #13](https://github.com/SindreYang/sindre_cgal/pull/13) `544447fa`，[首轮原生 CI](https://github.com/SindreYang/sindre_cgal/actions/runs/49136600435) 两平台各 2,047 通过、1 失败，合法形状的空点列被归错为形状错误。`e1c2ee0` 区分形状／有限值错误和点数范围错误，保留原拒绝门槛；[新双平台回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49142373851) Windows/Linux CPython 3.12 轮包均为 2,048 通过，含 12 项点列补面测试 |
| REP-HOLE-POLYLINE | REP-HOLE-POINTS-GUIDED | [为边界段提供关联面的第三点](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/triangulate_hole.h#L724-L797)，影响 3D／立方路径的二面角代价；原生提前成功的平面 CDT 不使用第三点 | [#66](https://github.com/SindreYang/sindre_cgal/pull/66) 已合并（`ffbbefa`），第三点仅用于非平面路径；独立 CGAL 6.2.1 对照验证对角线 1–3 → 0–2，归一化结果一致；[Linux CPython 3.12 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49619144972) 2,491 项及[既有对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49619145054) 85 项通过 |
| REP-SOUP-CLEAN | REP-SOUP-TRI / REP-SOUP-POLY | `clean_triangle_soup` 原生定长三角清理并重编索引；可变度数及独立清理操作未暴露。见[测试](../tests/test_soup_cleanup.py) | 三角已实现待验；多边形确认缺口 |
| REP-SOUP-ORIENT | REP-ORIENT-PRESERVE / REP-ORIENT-DUP | `orient_triangle_soup` 公开保拓扑模式；拒绝上游为修正方向复制顶点的改变拓扑结果 | 保拓扑已实现待验；复制输出确认缺口 |
| REP-STITCH | REP-STITCH-PAIR / REP-STITCH-AUTO | 指定半边对缝合；自动缝合全部/选定边界环。soup 清洗不等价 | [#63](https://github.com/SindreYang/sindre_cgal/pull/63) 已合并（`0fc7be9`），增加指定边对，初版仅支持顶点不重合的边对，端点坐标精确匹配；自动缝合不包含。独立 CGAL 原生对照保留 4 个面，仅选中边对合并（返回 1），未选接缝仍为边界；[Linux CPython 3.12 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49580590450) 2,478 项（含 6 项缝合）及[既有对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49580590287) 85 项通过 |
| REP-NONMANIFOLD | REP-NONMANIFOLD-DUP | 原生复制非流形顶点；当前内部检测不返回修复拓扑 | 确认缺口 |
| REP-DEGEN-EXACT / REP-DEGEN-NEAR | REP-DEGEN-TOPOLOGY / REP-DEGEN-THRESHOLD | [精确退化](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/repair_degeneracies.h#L1957-L2020)：顶点坐标重合或三点共线，区分选边与选面。 [近退化](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/repair_degeneracies.h#L605-L693)：选区是候选起点，可能影响邻面；针形折叠短边，帽形翻对边，或移除边界帽形；长度与高度上限的默认 0 表示不限。原生布尔值表示是否完成，不是网格有效性保证 | [现有网格修复](../src/repair.cpp) 的 soup 清理不等价。候选接口须保输入面行到原生描述符映射；未指定选区与显式空选区分别为全局与无操作。精确修复未实现；近退化草稿 [#59](https://github.com/SindreYang/sindre_cgal/pull/59) `6a341bf` 的 [Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49474698602/job/152303510208)／[manylinux](https://github.com/SindreYang/sindre_cgal/actions/runs/49474698602/job/152303510233) 两项回归期待完成却收到 `False`，固定源码表明边界帽形远端顶点若也在边界，上游会拒绝此次移除；保留 `False`／几何不变回归，另加内部远端顶点的可修案例。`e7d75d0` 同步 #57 后 [Windows/Linux 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49482804325)各通过 2,438 项；再同步 #58 至 `a966761`，[最终组合树安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49494092925) Windows/Linux CPython 3.12 各通过 2,440 项，[同输入对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49494093195) 双平台通过，已原树合入 `3b63866` |
| BOOL-COREFINE | BOOL-COREFINE-BOTH / BOOL-COREFINE-ONE / BOOL-COREFINE-CONSTRAINTS | [原生公开入口](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/corefinement.h#L690-L776)细分开口三角表面，可单边保留另一输入不修改，或传播原约束至细分及公共交边。双侧皆不可修改时不执行；[上游用例](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_corefine.cpp#L35-L87) | 确认缺口：布尔内部调用、只返回一个切开网格或相交线，不等价于返回两份原输入的一致细分／源约束。基础方案以无自交的开口交叉片核对共享接缝、两侧面积与朝向，不要求闭壳，保持输入数组不变；双侧草案 [#58](https://github.com/SindreYang/sindre_cgal/pull/58) 原 `bef6c84` 两平台的交叉开口片回归均失败：旧断言误纳入交线范围外的共线边。`8ac9756` 仅更正测试，仍要求两侧各有完整真实接缝、共享边集合匹配，并保留面积、朝向及输入不变检查；[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49474440716/job/152302641245)／[manylinux](https://github.com/SindreYang/sindre_cgal/actions/runs/49474440716/job/152302641274) CPython 3.12 安装包旧主线各 2,416 项通过，同步 #57 后 `d307771f` 的 [CPython 3.12 Windows／manylinux 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49482735565)各通过 2,425 项，[既有对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49482735572)各 84 项（不包含新共细化专用独立 oracle），已合入 `bbfa73c`，合入树与测试树一致；单侧与约束传播仍未实现 |
| BOOL-BOOLEAN | BOOL-BOOLEAN-MANIFOLD / BOOL-BOOLEAN-EDGES / BOOL-BOOLEAN-SOURCE | 原生并、交、差；相交边与来源分别为同算法的输出模式；区分合法空结果和非流形失败 | 已实现待验 |
| BOOL-BOOLEAN | BOOL-BOOLEAN-MULTI / BOOL-BOOLEAN-SOUP | [原生多输出](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/corefinement.h#L139-L275)一次共细化后可请求并、交、A−B、B−A，分别返回合法性状态；未请求、合法空结果与非流形失败要区分。独立的 [Non_manifold_output_visitor](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/corefinement.h#L52-L132) 将对应结果抽取为点与多边形索引，绑定本次两个输入实例 | 现有[布尔调用](../src/booleans.cpp)为逐操作分派，不等于多结果共用细化；soup 不能作为默认失败后备。CGAL 6.2.1 EPECK 独立 C++ 同输入基准（单 Linux）：嵌套盒共享部分顶面，U/I 精确体积 64/8，已请求 B−A 合法空，未请求 A−B 的原生标志也为真，因此包装必须独立保存请求掩码。两输入各得到四条相同交边。[Draft #61](https://github.com/SindreYang/sindre_cgal/pull/61) `863df4c` 增加 Python 入口和同输入对照，绑定已通过语法编译，补洞 #60 与本项进入 `6970b65` 组合验收：[manylinux 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49512403353/job/152430460686)通过 2,454 项，[直接 CGAL 对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49512403372/job/152430264633)通过 85 项（含 multi 新用例）；[Windows 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49512403353/job/152430460518)同为 2,454 项，[Windows 同输入对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49512403372/job/152430265078)同为 85 项（含新增 multi）；以同一树合入 `4c24e06`，不含 soup |
| BOOL-CLIP | BOOL-CLIP-PLANE-OPEN / BOOL-CLIP-PLANE-CAPPED | 平面 ± 两侧、开口/封口由 `clip_mesh_plane` 直接支持。见[测试](../tests/test_mesh_plane_clip.py) | 已实现待验 |
| BOOL-CLIP | BOOL-CLIP-NONCOMPACT | [开口平面裁剪可不保留共面三角面](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_pmp_clip.cpp#L326-L339)；实体封口不提供同语义 | [Draft #15](https://github.com/SindreYang/sindre_cgal/pull/15) `8546b8c` 将 `keep_coplanar` 加入原接口，默认不变；[同提交双平台构建](https://github.com/SindreYang/sindre_cgal/actions/runs/49149543519)各 2,041 标准（含五项新增）＋81 既有独立对照通过；[独立 Windows／manylinux 轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49149543554)同为各 2,041 通过；与 #14 在原生、Python 封装、测试三个文件有真实文本冲突；隔离整合后从源码构建 Linux CPython 3.12 原生模块，组合专项 16/16，未运行组合 Windows 或生产 wheel，不改两个原 PR |
| BOOL-CLIP | BOOL-CLIP-MESH-SURFACE / BOOL-CLIP-MESH-VOLUME / BOOL-CLIP-MESH-NONCOMPACT / BOOL-CLIP-MESH-READONLY | [网格裁剪器](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L799-L911)可以裁开口目标，裁剪器有定向体边界要求；原生普通模式可细分两个副本，失败不能当成成功裁剪；[反向裁剪器官方用例](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_pmp_clip.cpp#L250-L294)得到补侧，不擅自重定向 | 缺口；原生不可修改裁剪器与仅保持 Python 输入数组不变不同 |
| BOOL-CLIP | BOOL-CLIP-BOX-SURFACE / BOOL-CLIP-BOX-VOLUME / BOOL-CLIP-BOX-NONCOMPACT | [原生轴对齐盒](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L1140-L1247)构造同内核盒三角面；[官方象体封口裁剪](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_pmp_clip.cpp#L75-L86) | 确认缺口；可优先做严格非退化盒和开口目标，和 #14/#15 的接口文件修改统一安排 |
| BOOL-SPLIT | BOOL-SPLIT-MESH / BOOL-SPLIT-PLANE / BOOL-SPLIT-BOX / BOOL-SPLIT-MESH-READONLY | [网格／平面／轴对齐盒原生切开](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L1250-L1568)保留两侧并复制接缝，不封口；[开口网格裁切器官方样本](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_pmp_clip.cpp#L790-L825) | 网格已由 [原接口](../src/sindre_cgal/booleans.py#L236)公开并有[测试](../tests/test_booleans.py#L90)，本地副本不修改调用者数组；真正不修改原生裁切器以及按平面／盒切开均缺，不能用 #14 共缝加边代替 |
| BOOL-AUTOREFINE | BOOL-AUTOREFINE-SNAP / BOOL-AUTOREFINE-RAW | `repair.autorefine` 原生迭代吸附、可调迭代和网格，未开放不吸附模式。修复包交叉引用，不重复计数 | 吸附已实现待验；不吸附确认缺口 |
| BOOL-ISOVALUE | BOOL-ISOVALUE-MESH | 等值集细化后返回网格/受限边；现等值线/测地线只内部调用 | 确认缺口 |
| BOOL-SLICER / BOOL-CURVES | BOOL-SLICER-PLANES / BOOL-CURVES-MESH | 公开原生平面切片轮廓、两网格交线 | 已实现待验 |

上游 `PMP::experimental::remove_self_intersections` 暂不纳入稳定绑定，正式稳定后复核；它不是稳定的 soup autorefinement，不能将二者混计。

## 距离、AABB 及近邻搜索

证据：[CGAL AABB_tree](https://github.com/CGAL/cgal/blob/v6.2.1/AABB_tree/include/CGAL/AABB_tree.h)、[CGAL Spatial_searching](https://github.com/CGAL/cgal/tree/v6.2.1/Spatial_searching/include/CGAL)、[CGAL 距离](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h)、[AABB 实现](../src/aabb.cpp)、[近邻实现](../src/point_search.cpp)、[空间测试](../tests/test_spatial.py)、[距离与分类测试](../tests/test_mesh_spatial_queries.py)、[点搜索测试](../tests/test_point_search.py)。确认缺口前扫描了该基线全部 275 个源文件。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| AABB-01 | AABB-01-TRI3 / AABB-01-POLYLINE | 三维三角 soup 最近点+原面 ID+平方距离；折线最近点仅位置，二维使用 z=0 提升 | 已实现待验 |
| AABB-02 | AABB-02-SEGMENT-IDS / AABB-02-EXISTS-COUNT | 有限三维线段命中原面 ID，接触算交点；存在性和计数可由结果组合，不计作原生提前退出 | 已实现待验 |
| AABB-02 | AABB-02-SEGMENT-GEOMETRY | 返回交点或重合线段及原 primitive ID；只有 ID 不能等价表达 | [#67](https://github.com/SindreYang/sindre_cgal/pull/67) 已合并 `9f470a3c`；可选返回有限线段的交点或重合线段与原面 ID，默认仅 ID；[Linux CPython 3.12 wheel](https://github.com/SindreYang/sindre_cgal/actions/runs/49630881740/job/152851589000) 2,493 项，独立既有 [CGAL 对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49630881705/job/152851324623) 85 项；实测合并树与主线一致 |
| AABB-02 | AABB-02-RAY-FIRST / AABB-02-RAY-ALL / AABB-02-INDEX-2D | 正向射线最近原始交点、全部命中、二维 primitive 相交；投影 API 的双向任意命中、回退及无 ID 不是等价 | 最近正向射线由 [#10](https://github.com/SindreYang/sindre_cgal/pull/10) 实现；固定提交 `4d93cb64` 的原生 wheel 在 [Linux](https://github.com/SindreYang/sindre_cgal/actions/runs/49126395504/job/151119214941)／[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49126395504/job/151119214949) 各 2,039 项通过，含 `test_spatial.py`；全部正向命中由 [#68](https://github.com/SindreYang/sindre_cgal/pull/68) 合并 `9a2ed2d6`：返回原面编号与点或交段，保留同几何的不同原面；[Linux CPython 3.12 wheel](https://github.com/SindreYang/sindre_cgal/actions/runs/49644165628/job/152899034911) 2,494 项、[既有对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49644165477/job/152898901383) 85 项，合并树一致；原生二维有限线段查询由 [#70](https://github.com/SindreYang/sindre_cgal/pull/70) 合并 `54d2c13a`，按原线段编号返回；[Linux wheel](https://github.com/SindreYang/sindre_cgal/actions/runs/49666296005/job/152978295211) 2,502 项、[既有对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49666296397/job/152978153920) 85 项，合并树一致。二维其余查询不计覆盖 |
| AABB-02 | AABB-02-ANY-ID / AABB-02-ANY-GEOMETRY / AABB-02-RAY-SKIP | [任意命中](https://github.com/CGAL/cgal/blob/v6.2.1/AABB_tree/include/CGAL/AABB_tree.h#L237-L352)按遍历返回一个原始面 ID，或返回几何加 ID，不保证距离顺序；指定跳过的 primitive 可改变前向最近射线的结果。最近命中的仅 ID 投影不另计，也不把原生短路存在性和计数优化当作新增结果算法 | 任意命中 ID／几何由 [#65](https://github.com/SindreYang/sindre_cgal/pull/65) 合并（`ed245d1`），[Linux CPython 3.12 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49606040487) 2,490 项及[既有 CGAL 对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49606040080) 85 项通过；[#64](https://github.com/SindreYang/sindre_cgal/pull/64) 已合并（`1f284ae`），按输入面号跳过；[Linux CPython 3.12 安装包](https://github.com/SindreYang/sindre_cgal/actions/runs/49593317007) 2,488 项（新增 10 项）与[既有 CGAL 对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49593317071) 85 项通过 |
| AABB-01 | AABB-01-DIST-NO-KD / AABB-01-DIST-CUSTOM-KD / AABB-01-DIST-QUERY-HINT | [距离查询种子策略](https://github.com/CGAL/cgal/blob/v6.2.1/AABB_tree/include/CGAL/AABB_tree.h#L380-L477)：关闭默认辅助树、自定义经验证在面上的采样点及面 ID、每次查询显式给出经验证在面上的 hint，分别控制内部搜索。随意给离面 hint 可能被当成候选点返回，不能直接公开不受约束的坐标入口 | 现有 [AABB 初始化](../src/aabb.cpp)仅启用默认辅助树；三种策略未公开，不新增算法计数 |
| SPAT-01 | SPAT-01-K-EXACT | `PointKDTree` 三维欧氏距离精确固定 k 最近/最远，内部增量搜索不等于公开遍历。float 输入不是精确算术 | 已实现待验 |
| SPAT-01 | SPAT-01-K-EPS / SPAT-01-BROWSE / SPAT-01-METRIC | 近似 epsilon、渐进遍历、其他维度及距离度量未公开 | 确认缺口 |
| SPAT-02 | SPAT-02-RANGE-EXACT / SPAT-02-RANGE-FUZZY | 闭球和闭盒范围均有；非零 epsilon 模糊范围未公开 | 精确已实现待验；模糊确认缺口 |
| DIST-01 | DIST-01-BOUNDED / DIST-01-BOUNDED-SYMMETRIC | [有向误差界](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h#L2470-L2550)与[双向最大值](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h#L2552-L2606)实际由 `get_mesh_hausdorff_distance(..., symmetric=...)` 分别调用；上游有界版本明确仍仅串行 | 已实现；[专项](../tests/test_mesh_spatial_queries.py#L21)覆盖平行／包含三角形，[上游启发用例](../tests/test_upstream_surface_regression.py#L155)检验重细分与面内极值；未把这些 Python 用例当成独立 C++ 对照 |
| DIST-01 | DIST-01-MATCH-FACES / DIST-01-THRESHOLD / DIST-01-THRESHOLD-SYMMETRIC | [默认共有三角面匹配预处理开关](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h#L2499-L2505)需两侧都启用才生效；[原生阈值判定](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h#L2611-L2685)支持单向和双向，目标是判定而非返回标量估计；边界误差带以官方源码为准 | 共有面预处理开关仍未公开；有向、双向阈值判定由 [Draft #17](https://github.com/SindreYang/sindre_cgal/pull/17) `6e335f2` 直接调用 CGAL 原生判定。拒绝非正阈值，避免 CGAL 6.2.1 的提前返回 `true`；误差带内不作精确证明。[Windows／manylinux 双平台原生轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49149666383)各 2,053 通过，含 17 项新专项 |
| DIST-02 | DIST-02-SAMPLED / DIST-02-SAMPLED-SYMMETRIC | [采样版有向／双向距离](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h#L1174-L1223)以源面采样估计；即使误差小也没有面-面误差界合同 | 无对应绑定；不把 AABB 批量距离或有界误差估计计为此算法 |
| DIST-03 | DIST-03-POINT2MESH / DIST-03-MESH2POINT | 点到网格最大距离可由 AABB 平方距离组合；[连续面到点集分支加界](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h#L1225-L1302)的最大距离不能只测网格顶点 | 点到面组合已实现待验；反向确认缺口 |
| DIST-04 | DIST-04-SAMPLING / DIST-04-GRID / DIST-04-MC-FACE / DIST-04-MC-EDGE / DIST-04-SOUP-RANDOM / DIST-04-SOUP-MC | 原生[网格采样](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h#L769-L896)区分全局随机、网格步距、逐面／逐边随机（按数量或密度），[三角汤采样](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_mesh_processing/include/CGAL/Polygon_mesh_processing/distance.h#L955-L1048)另有全局及逐面模式；顶点开关不等于格点采样 | [同名函数](../src/sindre_cgal/simplex_sampling.py#L29)只重叠部分随机面语义；不把同名或逐面调用简单采样计成原生模式已接 |
| DIST-05 | DIST-05-CLASSIFY | `ClosedMeshClassifier` 用 `Side_of_triangle_mesh` 返内部/边界/外部分类，不是带符号距离 | 已实现待验 |

首个实现候选优先保原子操作和原有入口，推荐：网格近退化选区修复（阈值及索引/拓扑合同）；AABB 有几何输出的最近射线；补洞公平化（保持补片索引、锁定边界）。折线最近点的防御性输入检查另由 [#8](https://github.com/SindreYang/sindre_cgal/pull/8) 推进，已在固定提交 `565434a` 的 [Linux／Windows CPython 3.12 原生轮子](https://github.com/SindreYang/sindre_cgal/actions/runs/49120611420) 分别通过 2,050 项，尚未合并：核对 Python 与 C++ 是否一致拒绝无效宽度及非有限坐标，保留已有合法空值及混合二维/三维行为，分别回归。

## Alpha Wrap 与等值面：补充核对

证据：[CGAL Alpha_wrap_3](https://github.com/CGAL/cgal/tree/v6.2.1/Alpha_wrap_3)、[CGAL Isosurfacing_3](https://github.com/CGAL/cgal/tree/v6.2.1/Isosurfacing_3)、[Alpha Wrap 绑定](../src/alpha_wrap.cpp)、[等值面绑定](../src/grid_isosurface.cpp)、[点云包裹用例](../tests/test_alpha_wrap_points.py)、[等值面用例](../tests/test_grid_isosurface.py)。仍是部分核对，已有用例不替代本轮双平台运行。

| 算法 ID | 模式 ID | 原生能力与约束 | 当前状态 |
|---|---|---|---|
| REC-AW3 | REC-AW3-01 / REC-AW3-02 | 直接调用 Alpha Wrap 的点云与索引三角 soup 输入，输出外壳做闭合和自交检查。未带额外语义的网格图输入可用索引 soup 表达，不重复包装；包裹是允许偏移和拓扑改变的重建 | 已实现待验 |
| REC-AW3 | REC-AW3-03 | [官方例子](https://github.com/CGAL/cgal/blob/v6.2.1/Alpha_wrap_3/examples/Alpha_wrap_3/wrap_from_cavity.cpp)经公开函数传入 cavity seeds；本库未公开，且种子未列于正式参考的命名参数文档 | 候选模式，先核实稳定性和输入合同 |
| REC-AW3 | REC-AW3-04 | 混合退化的 soup 需验证严格包容及顶点流形。当前拒绝全部零面积三角输入；[简单开口测试](../tests/test_repair.py)不证明全部退化输入的上游合同 | 当前合同较窄，上游行为和真实数据待验 |
| REC-ISO-MC | REC-ISO-01 | 原生 Marching Cubes；规则网格、标量等值、自动场插值 | 已实现待验 |
| REC-ISO-TMC | REC-ISO-02 | 原生 Topologically Correct Marching Cubes；共享球体/平面测试不验证歧义单元拓扑，待补鞍点及隧道 | 已实现待验 |
| REC-ISO-DC | REC-ISO-03 / REC-ISO-04 | 原生 Dual Contouring 四边形；三角输出是绑定将四边形沿对角线拆分，并非原生 DC 插入边与等值面交点的三角化 | 三角组合与原生四边形均已实现待验 |
| REC-ISO-DOMAIN | REC-ISO-05 | 文档展示自适应八叉树，但明确可能裂隙及失去拓扑保证；不能当成稳定生产合同 | 候选模式，待明确纳入条件 |
| REC-ISO-DOMAIN | REC-ISO-06A / REC-ISO-06B / REC-ISO-06C / REC-ISO-06D | 分开核对解析值、用户梯度、解析有限差分步长、交点方法选择。当前规则数组自动求梯度；默认 MC/TMC 线性插值、DC 二分，不是两种插值都缺失 | 可选模式候选，当前入口均未公开 |
| REC-ISO-DC | REC-ISO-07 / REC-ISO-08 | 原生 DC 三角化、允许最优顶点出单元；现入口强制原生四边形及单元内放置，用户三角输出不等价 | 确认可见入口缺口，待全库等价核对 |
| REC-ISO-DOMAIN | REC-ISO-09 | 上游有 TBB 并行模式；本库显式 Sequential_tag。仅执行策略，不重复计作算法；不加默认依赖 | 候选模式 |

上游标成 `SKIP_IN_MANUAL` 的内部 MC 参数、Alpha Wrap 通过内部类演示的混合 oracle、暂停/复用与体提取不计入稳定模式；等价的默认 offset 重载、概念或模板实例化均不单独计数。建议专项验收：对薄壁及歧义单元测拓扑，对 DC 两种三角化通过输出顶点与面来源区分，不只查面是三角形。Alpha Wrap 需分别验证输入包含性、边界情况下的退化过滤和正的物理长度参数。

## 方向、体域和非流形：补充核对

固定上游：[orientation.h](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/orientation.h)、[manifoldness.h](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/manifoldness.h)、[soup 定向扩展](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/orient_polygon_soup_extension.h)。在基线 275 个 C++/Python 源文件中区分内部守卫和公开输出。

| 算法 ID | 模式 ID | 原生能力与证据 | 当前状态 |
|---|---|---|---|
| REP-MESH-ORIENT | REP-MESH-ORIENT-COMPONENT / REP-MESH-ORIENT-NESTED | 各闭壳独立向内/外 vs 按嵌套壳体约束体域方向。后者目前仅用于内部 `skin_surface_validation`；共享边 soup 定向不是两者之一 | 确认公开缺口 |
| REP-MESH-ORIENT-QUERY | REP-MESH-OUTWARD / REP-MESH-BOUNDS-VOLUME | 闭壳朝向检测与嵌套体域有效性查询有不同语义。[方向感知判定](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/orientation.h#L1237-L1295)要求闭合、三角、无自交；全部顶层向内可表示无界体域，不能用水密、朝外或单个符号体积替代。目前只作为内部守卫 | 朝向查询仍缺；体域判定已提交 [Draft #11](https://github.com/SindreYang/sindre_cgal/pull/11) `8261e752`，[Linux](https://github.com/SindreYang/sindre_cgal/actions/runs/49130494354/job/151132308763)／[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49130494354/job/151132308742) 原生 wheel 各 2,051 项通过，含 15 项体域专项；既有上游对照两平台各 81 项通过，但不含新增体域函数的上游 oracle，也不代表体域分组 |
| REP-VOLUME-COMPONENTS | REP-VOLUME-COMPONENT-LABELS / REP-VOLUME-COMPONENT-DIAGNOSTICS | 面到体域标签（尊重/忽略方向），另返表面分组、直接包含关系与错误诊断；忽略方向时不报告方向向量。公开实现仍要求闭合，且不应将孤立顶点交给原生函数。`get_polygon_mesh_connectivity` 只给表面邻接数据 | 确认公开缺口 |
| REP-VOLUME-COMPONENTS | REP-VOLUME-COMPONENT-INTERSECTION-DIAGNOSTICS | [可选择检测相交](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/orientation.h#L665-L824)；区分单壳自交与不同壳互交，可附相交壳 ID 对；默认由调用者保证无交。组合诊断需另做上游输出比对 | 确认公开缺口，首批严格查询不包含此模式 |
| REP-MESH-REVERSE | REP-MESH-REVERSE-ALL / REP-MESH-REVERSE-SELECTED | 面整体反序可用简单数组操作等价，选区不得用未经检查的任意面集合；上游规定结果拓扑无效为未定义行为 | 整体暂不重复绑定；选区确认缺口，低优先 |
| REP-REVERSIBLE-STITCH | REP-REVERSIBLE-STITCH-COMPONENT | 反转可兼容的连通分量再缝合，可设面数限制；不是已有 REP-STITCH 边对模式 | 确认公开缺口 |
| REP-SOUP-ORIENT-REFERENCE | REP-SOUP-ORIENT-CLOSEST-TRIANGLE | 按参考网格或参考三角 soup 的最近非退化三角形定向，没有公开的几何参考输入 | 确认公开缺口 |
| REP-NONMANIFOLD | REP-NONMANIFOLD-INSPECT / REP-NONMANIFOLD-DUP-MAP | 原生检查返回每个不连通伞面的代表入半边；单伞面夹缝可能只有一个代表，不能直接当成边界扇区分组。修复可返回原点及派生点 ID 分组，相关面可由严格保留的拓扑推导。当前有内部守卫但没有该输出；后者是已有 REP-NONMANIFOLD-DUP 的细分模式 | 确认公开缺口 |
| REP-NONMANIFOLD | REP-NONMANIFOLD-IS-VERTEX / REP-NONMANIFOLD-DUP-CONSTRAINTS | [单点布尔查询](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/manifoldness.h#L38-L52)独立于全网格代表半边；[复制时的约束标记](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/manifoldness.h#L394-L423)标记原点和派生点，不是修复过滤条件 | 确认公开缺口 |
| REP-SOUP-DETACH | REP-SOUP-DETACH-NONMANIFOLD | [固定版本实现](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/orient_polygon_soup_extension.h#L68-L82)只复制顶点并改角索引，不翻面；同向二面共享边也可被拆开。不得用坐标反查原点或走可能丢面的通用网格导入 | 已提交 [Draft #12](https://github.com/SindreYang/sindre_cgal/pull/12) `53f9350f`，保留面顺序及绕序并给出顶点来源；[Linux](https://github.com/SindreYang/sindre_cgal/actions/runs/49130496887/job/151132201156)／[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49130496887/job/151132200782) 的对照流程构建均跑过原生回归各 2,049 项（含 13 项拆分专项），并各通过 81 项既有 CGAL 对照；[Windows 独立 wheel 构建](https://github.com/SindreYang/sindre_cgal/actions/runs/49130496990/job/151132353992) 亦通过 2,049 项 |
| REP-SOUP-ORIENT | REP-SOUP-ORIENT-VISITOR | [原生定向 visitor](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Mesh_repair/include/CGAL/Polygon_mesh_processing/orient_polygon_soup.h#L529-L563)及其事件可报告复制、替换与翻面；已有严格定向入口不提供这些信息。无翻面的 soup 拆分不是等价功能 | 诊断候选，优先复用将来的定向修复入口 |

验收优先覆盖三层同心壳（外壳、内腔与内层实体）、独立外壳、缝合阈值与相交/开口拒绝；体域分区比较集合而非任意标签编号。非流形输入需分别覆盖共享点双面扇、三面共享边，严格保留输入面及可追踪索引，不能被内部网格导入静默丢面。后续先做体域查询/分组与非流形证据合同，暂不承诺共享实现。

## 二维排列：首批源码证据

关联 [SegmentArrangement2](../src/segment_arrangement.cpp)、[CircularArrangement2](../src/circular_arrangement.cpp) 以及 [线段测试](../tests/test_segment_arrangement.py)、[圆弧测试](../tests/test_circular_arrangement.py)。以下只计具不同输入或输出合同的模式，不把每种模板实例或点定位策略都算新算法。

| 算法 ID | 模式 ID | 原生语义和当前证据 | 状态 |
|---|---|---|---|
| ARR-BUILD | ARR-BUILD-SEG / ARR-BUILD-ARC / ARR-BUILD-CIRCLE | [聚合插入](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1991-L2053)和[圆与圆弧](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L4592-L4673)。两个入口使用原生范围插入；圆弧支持三点及混合直段。两半圆可拼形状，但形成两个来源，不等同单输入整圆 | 线段、圆弧已实现有专项；单输入整圆候选缺口 |
| ARR-DCEL | ARR-DCEL-TOPO / ARR-DCEL-PROVENANCE | [DCEL](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L225-L348)和[曲线数据装饰](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1184-L1200)。两者都有半边、面、边界环、重叠来源。子边到输入行映射不等同可编辑原始曲线历史 | 已实现有专项 |
| ARR-LOCATE | ARR-LOCATE-WALK / ARR-LOCATE-SWEEP | [点定位](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1300-L1400)与[原生批量扫描定位](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1627-L1665)。现有批量 Python 入口实际循环调用原生 walk；独立线段相交扫描不是定位 | walk 已实现；扫描定位候选缺口 |
| ARR-QUERY | ARR-QUERY-RAY / ARR-QUERY-ZONE / ARR-QUERY-DECOMPOSE / ARR-QUERY-INTERSECTS | [垂直射线](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1550-L1624)、[zone](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1692-L1712)、[全顶点垂直分解](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L2176-L2209)、[与已有排列相交判定](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1946-L1975)（含孤立点）有不同输出，与定位或独立线段相交扫描不等价 | 现有排列无入口，跨库等价待查 |
| ARR-EDIT | ARR-EDIT-CURVES / ARR-EDIT-POINT / ARR-EDIT-REMOVE | [增量曲线](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1724-L1858)、[插入点](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L1866-L1897)、[移除并合并](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L2130-L2172)更新原对象拓扑；插入点可以形成孤立点或分割边 | 现有对象构造后无公开编辑 |
| ARR-COMPOSE | ARR-COMPOSE-OVERLAY / ARR-COMPOSE-HISTORY | [通用叠加](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L6161-L6220)返回双来源关系，[双向曲线历史](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L6480-L6520)支持原曲线和诱导边之间关系；重建和来源数组不是等价替换 | 现有排列无入口 |
| ARR-DOMAIN | ARR-DOMAIN-UNBOUNDED | [无限直线、射线](https://github.com/CGAL/cgal/blob/v6.2.1/Arrangement_on_surface_2/doc/Arrangement_on_surface_2/Arrangement_on_surface_2.txt#L2293-L2335)，不是有限线段排列的无界面 | 现有排列无入口 |

仍待核对球面等域、其他稳定曲线族、观察器与读写。建议验收：切触或重叠曲线、批量恢复输入行号、射线命中顶点或无命中、zone 沿边重叠、overlay 双来源。

## 裁剪与平面加边补充核对

盒裁剪构造三角盒后进入网格裁剪；[闭合体裁剪等价布尔交](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L864-L911)，不重复计入。

| 算法 ID | 模式 ID | 固定源码和差异 | 状态 |
|---|---|---|---|
| BOOL-CLIP | BOOL-CLIP-SURFACE-SELF-INTERSECT | [网格只读裁剪器](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L864-L911)、[平面表面裁剪](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L966-L1001)可以接受自交表面，此模式覆盖封口和抛错选项；现有[绑定](../src/mesh_plane_clip.cpp)禁止自交 | 缺口；不能推断 split 也消费同名开关 |
| BOOL-CLIP | BOOL-CLIP-PLANE-CONVEX | [严格凸快路径](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L1027-L1034)须验证凸性、显式保持封口和三角化选项 | 缺口 |
| BOOL-PLANE | BOOL-PLANE-POLYGON-OUTPUT / BOOL-PLANE-CUT-PROVENANCE | [多边形面保留](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/clip.h#L966-L1001)不承诺封口不三角化；[visitor](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_pmp_clip.cpp#L1257-L1294)记录拓扑更改，与通用 Boolean 来源标记不同 | 多边形入口缺口，visitor 为候选 |
| BOOL-REFINE | BOOL-REFINE-PLANE | [沿平面交线原生加边](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/include/CGAL/Polygon_mesh_processing/refine_with_plane.h#L168-L217)，两侧皆保留，不复制缝；可记录交边或侧别，不等于轮廓输出或切开 | [Draft #14](https://github.com/SindreYang/sindre_cgal/pull/14) `1ef44b9` 已绑定平面加边，未公开标记／侧别；[同提交双平台对照构建](https://github.com/SindreYang/sindre_cgal/actions/runs/49142649232) Windows/Linux CPython 3.12 各 2,041 标准测试通过（含平面加边），另有既有 81 项通过；这 81 项不代表新增平面加边的独立对照。[独立 Windows／manylinux 轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49142649167)同为各 2,041 通过 |

[官方共面用例](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_pmp_clip.cpp#L326-L338)可区分保留及去除，[相邻四边形验收](https://github.com/CGAL/cgal/blob/v6.2.1/PMP_Boolean_operations/test/PMP_Boolean_operations/test_pmp_clip.cpp#L1045-L1062)证明原生加边拓扑。原生 split 实现不消费平面 clip 的自交选项。

## 曲面精确最短路径

仓库 [C++](../src/geodesics_exact.cpp) 与 [Python](../src/sindre_cgal/geodesics.py) 已使用原生求解。点投影和直接指定原面／重心坐标不等价。

| 算法 ID | 模式 ID | 固定源码和差异 | 状态 |
|---|---|---|---|
| GEO-SOURCE | GEO-SOURCE-VERTEX / GEO-SOURCE-PROJECTED / GEO-SOURCE-FACE | [源点接口](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/include/CGAL/Surface_mesh_shortest_path/Surface_mesh_shortest_path.h#L2334-L2411)接受顶点、或面和重心；现有顶点源及自动投影源 | 前两项已有；[Draft #16](https://github.com/SindreYang/sindre_cgal/pull/16) `6e65583` 按输入三角面原始顶点顺序解释重心坐标，通过顶点 ID 转换至原生半边顺序；不经过 XYZ 投影 |
| GEO-DIST | GEO-DIST-VERTEX-FIELD / GEO-DIST-VERTEX-SUBSET / GEO-DIST-FACE-QUERY | [距离查询](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/include/CGAL/Surface_mesh_shortest_path/Surface_mesh_shortest_path.h#L2534-L2586)可返距离及源序号；已有全顶点场，切片全场不是原生查询，几何路径附距离也不是连续点只查距离 | 全场已有；选区性能候选，指定面距离缺口 |
| GEO-PATH | GEO-PATH-VERTEX / GEO-PATH-PROJECTED / GEO-PATH-FACE / GEO-PATH-SIMPLEX | [几何路径](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/include/CGAL/Surface_mesh_shortest_path/Surface_mesh_shortest_path.h#L2680-L2729)已有顶点及投影目标；[有序单纯形](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/include/CGAL/Surface_mesh_shortest_path/Surface_mesh_shortest_path.h#L2590-L2674)原生返回顶点、半边与比例、面与重心，不能从 XYZ 还原 | 前两项已有；指定面几何路径已提交 Draft #16，含 15 项专项输入与几何用例，语法检查已过；Linux 独立 CGAL 6.2.1 C++ 小用例实跑返回距离 `sqrt(0.72)`、正确跨边经过 `(0.55,0.45,0)`，同坐标但断开的指定面判不可达。该证据不等于 Python wheel 通过，[manylinux 轮包首轮回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49149648205/job/151193464512)在旧复用求解器测试中发生进程段错误，已定位到 `exact_geodesic_distances` 调用栈，根因仍未确认，首次失败保留。新提交 `2f96433` 还原旧原生构造及成员布局，把新增面映射隔离在显式查询，并保留输入面顺序快照。两个提交使用本机诊断版 Python 原生扩展各重跑原三表达式 100 次，均未复现；这不等同生产 wheel。新提交显式跨边本机通过；[真实双平台 wheel](https://github.com/SindreYang/sindre_cgal/actions/runs/49155344102)均在旧 `exact_geodesic_distances` 调用失败（Linux abort，Windows access violation）。不进入可合并批次。新修订 `7470c08` 移除单一编译单元全局 STL vector 自动转换、仅私下解析新输入，保留原注册类转换；[上游 nanobind 文档](https://github.com/wjakob/nanobind/blob/v3.1.0/docs/faq.rst#L143-L168)和编译探针证实冲突，新增原生返回类型回归。[Linux 轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49161985212/job/151232900341)旧用例不再崩溃、共 2,037 通过；16 项新用例因 Python 方法被误放入 `HeatGeodesicSolver` 而失败，已查实不是旧包缓存。`dfdeb6f` 已把方法移回 `ExactGeodesicSolver` 并补变更日志，未改测试或 C++；[精确提交双平台原生回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49167969377)中，Linux／Windows x64 CPython 3.12 已安装生产 wheel，**各通过 2,053 项**（含 16 项新增；旧 geodesic 调用未再崩溃）。单纯形输出仍未实现 |
| GEO-LOCATE | GEO-LOCATE-RAY | [射线点命中](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/include/CGAL/Surface_mesh_shortest_path/Surface_mesh_shortest_path.h#L2990-L3092)返回面及重心，忽略共面线段，不等价 AABB 几何输出 | 缺口，低优先 |
| GEO-SOURCES | GEO-SOURCES-EDIT | [源点修改、序列树复用](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/include/CGAL/Surface_mesh_shortest_path/Surface_mesh_shortest_path.h#L2423-L2528)；现绑定只缓存网格／AABB，每次重置源 | 状态式候选 |

验收：[鞍点和边界网格](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/test/Surface_mesh_shortest_path/Surface_mesh_shortest_path_test_1.cpp#L109-L440)、[重心距离及序列](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/test/Surface_mesh_shortest_path/Surface_mesh_shortest_path_test_2.cpp#L203-L218)、[射线](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/test/Surface_mesh_shortest_path/Surface_mesh_shortest_path_test_4.cpp#L99-L152)、[源移除](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_shortest_path/test/Surface_mesh_shortest_path/Surface_mesh_shortest_path_test_5.cpp#L95-L176)。直接面坐标必须映射原面和顶点顺序，不能再次自动投影。按跨边、不可达、浮点边界与等长路径验收，现有分析场用例不当作新模式已验。

## 点集处理：已实现模式与实际缺口

[现有重建及预处理](../src/sindre_cgal/reconstruction.py#L184)、[全局平均间距及局部尺度](../src/sindre_cgal/pointset_scales.py)：网格简化、含源行号分层简化、WLOP 密度补偿、双边平滑、边缘感知上采样、Jet 平滑、PCA/Jet/VCM 估计法线后 MST 批处理均已有，不重造。下列拆分的原生选项不能靠看接口名算已覆盖。

| 分组 | 模式 ID | CGAL 6.2.1 合同及证据 | sindre_cgal 状态 |
| --- | --- | --- | --- |
| PSP-SUBSET | PSP-POISSON-ELIM / PSP-POISSON-PROGRESSIVE | [Poisson 固定数量消减与渐进输出](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/poisson_eliminate.h#L221-L279)、[官方测试](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/test/Point_set_processing_3/test_poisson_eliminate.cpp)；坐标退化可使自动半径为零，不能默默视为正确采样 | [Draft #21](https://github.com/SindreYang/sindre_cgal/pull/21) `af4578f` 校验有限且唯一坐标，再把 [原生坐标输出](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/poisson_eliminate.h#L447-L458)映回原行号；渐进不排序。隔离 Linux CPython 3.12 精确源原生 124/124（25 新＋99 既有）；[官方雷达点云](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/test/Point_set_processing_3/test_poisson_eliminate.cpp)得到 6,983/20,950 个唯一原行，3 邻域间距均值输入 0.712→输出 1.598→前半 1.760，验证上游不变量，不是独立 C++ 逐项结果对照；[双平台生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49168379441)中，Linux／Windows x64 CPython 3.12 安装回归 **各 2,061 项通过（含 25 项新增）** |
| PSP-SUBSET | PSP-GRID-MIN-COUNT / PSP-GRID-INDEXED | [网格最小占用与记录式点图](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/grid_simplify_point_set.h#L200-L232)、[官方索引用例](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/examples/Point_set_processing_3/grid_simplify_indices.cpp) | [已有坐标简化](../src/reconstruction.cpp#L106)只用默认占用，无源行号；分层保留行号不代表网格模式已有 |
| PSP-SUBSET | PSP-RANDOM-SUBSET | [百分比随机保留](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/random_simplify_point_set.h#L29-L68)，原地洗牌，不是 Poisson 或网格表面随机采样 | 原生未绑定；可用通用 NumPy，补齐优先级低 |
| PSP-GRAPH | PSP-CLUSTER / PSP-CLUSTER-ADJ | [点半径连接与可选簇间邻接](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/cluster_point_set.h#L62-L123)、[官方示例](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/examples/Point_set_processing_3/clustering_example.cpp) | 现有按边长切分的输入是显式边，不为无连接点建图 |
| PSP-OUTLIER | PSP-OUTLIER-PERCENT / PSP-OUTLIER-QUERY-RADIUS | [最大剔除百分比、球形邻域](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/remove_outliers.h#L111-L140)；球形搜索半径不等于距离阈值 | [现有原生入口](../src/reconstruction.cpp#L76)百分比固定 100%；Python 参数 `radius` 实际是平均间距乘数，得到邻域 RMS 距离阈值，不是球形搜索半径。[固定版本实现](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/remove_outliers.h#L224-L269)取整后可比名义比例多剔除不足一个点；阈值为零时只有百分比控制，配现有 100% 会全删。[球形邻域查询的稀疏回退](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/Point_set_processing_3/internal/Neighbor_query.h#L113-L168)仍会查询球外近邻，不承诺严格球形边界。独立 Linux GCC C++20 直接用固定 CGAL 6.2.1 对照 `x=(0,.1,.2,.4,3,20), y=z=0, k=2`：相对阈值 0.5、剔除 100%/20% 时保留前 4 行，10% 时保留前 5 行；距离阈值为零且剔除 100%/0% 分别保留零行/全部。旧 CPython 3.12 安装轮包同输入 `radius=0/0.5/1` 分别保留 0/4/5 行，验证公开文档与实际搜索语义不符。基于 #21 的本地顺序补丁为现有入口增加独立关键字百分比，保留默认与原生旧三参数调用。隔离 Linux x64 CPython 3.12 已编译链接完整原生模块，18/18 项通过（17 新＋1 既有）；[官方 .cmd 的四份原始夹具](https://github.com/CGAL/cgal/tree/v6.2.1/Point_set_processing_3/test/Point_set_processing_3)均采用 24 邻、5%、零距离阈值，Python 保留数分别为 `before_upsample` 807/850、`fin90_with_PCA_normals` 719/757、`sphere_1k` 997/1050、`sphere_20k` 19950/21000；四组全部原始行保留集合与独立 CGAL 6.2.1 C++ 完全一致，不比较并列项顺序。[Draft #24](https://github.com/SindreYang/sindre_cgal/pull/24) `1f0482b` 仅以 #21 为基底，未修改 #21；Windows 与生产轮包未验，常规拉取请求构建仅自动触发到 main 的请求，尚待相应轮包验证。不在本补丁增加球形搜索 |
| PSP-VCM | PSP-VCM-K / PSP-VCM-COVARIANCE / PSP-VCM-FEATURE-EDGE | [固定 k 卷积及 Voronoi 协方差](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/vcm_estimate_normals.h#L228-L276)、[由 VCM 查边](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/vcm_estimate_edges.h#L23-L74)，[官方测试](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/test/Point_set_processing_3/vcm_all_test.cpp) | 当前 VCM 法线只映射浮点卷积半径；局部 PCA 不替代 Voronoi 协方差 |
| PSP-ORIENT | PSP-MST-STANDALONE / PSP-MST-SEEDS / PSP-MST-RADIUS | [读取输入法线、指定传播源、球形搜索](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/mst_orient_normals.h#L533-L596) | 已有固定 k 的估计法线后再定向；未暴露独立定向、固定源和半径 |
| PSP-ORIENT | PSP-SCANLINE-ID / PSP-SCANLINE-ANGLE / PSP-SCANLINE-FALLBACK | [按采集轨迹的定向模式](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/scanline_orient_normals.h#L361-L452)、[官方示例](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/examples/Point_set_processing_3/orient_scanlines_example.cpp) | 缺口，仅针对扫描顺序可靠的 2.5D 点，不以普通 MST 冒充 |
| PSP-STRUCTURE | PSP-STRUCTURE-PLANES | [按已分组平面重采样并构造边及角](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/structure_point_set.h#L1475-L1559)、[官方测试](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/test/Point_set_processing_3/structuring_test.cpp) | 已有平面探测只返回标签／平面，不能代替结构化重建 |
| PSP-SCALE | PSP-SCALE-GLOBAL-K / PSP-SCALE-GLOBAL-RANGE | [原生全局 k 尺度](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/estimate_scale.h#L516-L575)、[原生全局距离尺度](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/estimate_scale.h#L657-L724)以局部量的中位秩输出 | 局部接口已有，不能把平均间距当全局中位尺度；组合时仍需核验秩和归一化 |
| PSP-JET | PSP-JET-FIT-NORMAL / PSP-JET-FIT-SMOOTH / PSP-JET-NEIGHBOR-RADIUS | [法线拟合阶次和搜索](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/jet_estimate_normals.h#L128-L151)、[平滑拟合及 Monge 阶次](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_processing_3/include/CGAL/jet_smooth_point_set.h#L129-L159) | 当前算法已绑定；阶次固定或沿用默认，未映射球形邻域，非整项缺失 |

## 形状检测：RANSAC 与区域生长

| 分组 | 模式 ID | CGAL 6.2.1 合同及证据 | sindre_cgal 状态 |
| --- | --- | --- | --- |
| SD-RANSAC | SD-RANSAC-PLANE / SD-RANSAC-SPHERE / SD-RANSAC-CYLINDER / SD-RANSAC-CONE / SD-RANSAC-TORUS | [五种原生解析形状](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/include/CGAL/Shape_detection/Efficient_RANSAC)，均消费点与法线 | [C++ 实例化](../src/shape_ransac.cpp#L173)与[专项](../tests/test_shape_ransac.py#L62)已有；拟合平面和未分配点可从已有类型／标签取，不另计缺口 |
| SD-RANSAC | SD-RANSAC-SPATIAL-CLUSTER / SD-RANSAC-PARAM-CLUSTER | [连通性能力与分支](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/include/CGAL/Shape_detection/Efficient_RANSAC/Shape_base.h#L111-L158)可按三维树或形状参数域分组；原生 torus 不走参数域路径 | 现有 [SpatialShape](../src/shape_ransac.cpp#L53)强制 3D；参数域是独立可选缺口，需要网格内存上限，不默认替换 |
| SD-RANSAC | SD-RANSAC-CANCEL / SD-RANSAC-PREPROCESS-REUSE / SD-RANSAC-CUSTOM-FACTORY | [进度取消、预处理复用、可注册形状](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/include/CGAL/Shape_detection/Efficient_RANSAC/Efficient_RANSAC.h#L300-L475) | Python 静态入口无这三项；状态／自定义策略列低优先，而非给三张无功能包装 |
| SD-RG | SD-RG-POINT-PLANE / SD-RG-POINT-KNN / SD-RG-POINT-SORT-FIT / SD-RG-POINT-RADIUS / SD-RG-POINT-INPUT-ORDER | [3D 点集平面策略](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/include/CGAL/Shape_detection/Region_growing/Point_set.h#L27-L40)、[球形邻域](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/include/CGAL/Shape_detection/Region_growing/Point_set/Sphere_neighbor_query.h#L117-L182)与不传种子排序的原生顺序 | [前三项已绑定](../src/shape_detection.cpp#L48)；原输入顺序可由 [#69](https://github.com/SindreYang/sindre_cgal/pull/69) 的 `sort_seeds=False` 选择，合并 `11e8565a`，默认拟合排序不变，[Linux CPython 3.12 wheel](https://github.com/SindreYang/sindre_cgal/actions/runs/49655981363/job/152941463617) 2,500 项；可选球形邻域由 [Draft #71](https://github.com/SindreYang/sindre_cgal/pull/71) 实现；旧主线 Linux 安装包 2,510 项通过，已同步 #70，最终合并树待验 |
| SD-RG | SD-RG-POINT-LINE2 / SD-RG-POINT-CIRCLE2 / SD-RG-POINT-SPHERE3 / SD-RG-POINT-CYLINDER3 | [固定原生点集 Region 接口](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/include/CGAL/Shape_detection/Region_growing/Point_set.h#L27-L40)的 2D 线／圆、3D 球／柱；不同于 RANSAC | 确认缺口，不扩成没有原生实例化的 3D 线 |
| SD-RG | SD-RG-MESH-PLANE-LSQ / SD-RG-MESH-PLANE-SEED / SD-RG-MESH-SORT-AREA / SD-RG-MESH-REGION-BOUNDARIES | [网格一环邻域、最小二乘／种子固定平面、排序和边界](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/include/CGAL/Shape_detection/Region_growing/Polygon_mesh.h#L27-L33)，[官方网格示例](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/examples/Shape_detection/region_growing_planes_on_polygon_mesh.cpp) | 网格 SDF 分割、既有平面正则化不是此算法；[Draft #20](https://github.com/SindreYang/sindre_cgal/pull/20) `0d4ad45` 直接用一环与网格最小二乘策略，保留原面索引，未分组为 `-1`；隔离 Linux CPython 3.12 原生 33/33（19 新网格＋14 既有点云），含 [官方立方体数据](https://github.com/CGAL/cgal/blob/v6.2.1/Data/data/meshes/cube-sd.off)三角化适配而非不修改输入的 C++ 对照；[双平台生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49168294541)均已安装实跑，Linux x64 与 Windows x64 CPython 3.12 **各 2,055 项通过（含 19 项新增）**。其他三种模式仍分开登记 |
| SD-RG | SD-RG-SEGMENT-LINE-LSQ / SD-RG-SEGMENT-LINE-SEED / SD-RG-SEGMENT-SORT-LENGTH | [原生 2D 线段输入策略](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/include/CGAL/Shape_detection/Region_growing/Segment_set.h#L27-L30)，[官方线段示例](https://github.com/CGAL/cgal/blob/v6.2.1/Shape_detection/examples/Shape_detection/region_growing_lines_on_segment_set.cpp) | 确认缺口，与无拓扑点集的 2D 线检测分开 |

## 二维三角剖分

证据：[固定版上游包](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation_2)、[Delaunay 绑定](../src/triangulation.cpp#L23-L52)、[约束绑定](../src/constrained_triangulation.cpp#L10-L52)、[平面对照测试](../tests/test_upstream_planar_regression.py#L41-L125)。本轮仅登记下列子集。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| TRI2-DT | TRI2-DT-FINITE-FACES / TRI2-DT-LOW-DIM-EMPTY | 普通二维 Delaunay 返回有限三角面，低维返回空面；官方 `triangulation_prog1.cin` 坐标已有凸包与精确外接圆不变量回归，另有低维用例 | 已绑定；不把这些不变量当作独立 C++ 同输入逐面结果 |
| TRI2-CDT | TRI2-CDT-EPECK-CROSSING / TRI2-CDT-HOLE-RINGS / TRI2-CDT-CURVE-NO-HOLE | 精确构造的相交约束可被拆分；边界环和孔环与普通闭合约束曲线的域语义不同；已有官方 5×5 交叉夹具、环和曲线用例 | 已绑定，对照不代表公开子约束身份 |
| TRI2-HIERARCHY | TRI2-CDT-HIERARCHY-SOURCE / TRI2-CDT-HIERARCHY-CONTEXTS | [原生约束层级](https://github.com/CGAL/cgal/blob/v6.2.1/Triangulation_2/include/CGAL/Constrained_triangulation_plus_2.h)区分输入约束上的顶点序列与每条子约束对应的上下文；现有 CDT 内部使用层级但未暴露遍历 | 缺口，需保留原约束标识 |
| TRI2-LOCATE | TRI2-TRI-LOCATE | [原生定位类型](https://github.com/CGAL/cgal/blob/v6.2.1/Triangulation_2/include/CGAL/Triangulation_2.h#L228-L234)区分顶点、边、面和凸包外等；现有 Voronoi 定位是对偶接口，不能当作此接口 | 未直接绑定；不重复封装已有对偶定位 |
| TRI2-REGULAR | TRI2-REGULAR-WEIGHTED / TRI2-REGULAR-HIDDEN / TRI2-REGULAR-NEAREST-POWER | [原生二维加权正则三角剖分](https://github.com/CGAL/cgal/blob/v6.2.1/Triangulation_2/include/CGAL/Regular_triangulation_2.h)支持隐藏加权点及最近功率点；加权 Alpha Shape 和周期三维正则剖分不是同模式 | 缺口；优先静态加权面与可见／隐藏原始行，不先公开有状态句柄 |

## 二维直骨架与偏移

证据：[上游固定版本](https://github.com/CGAL/cgal/tree/v6.2.1/Straight_skeleton_2)、[原生绑定](../src/straight_skeleton_2.cpp)、[Python 入口](../src/sindre_cgal/straight_skeleton_2.py)、[仓库现有测试](../tests/test_straight_skeleton_2.py)。Linux x64 CPython 3.12 安装 v1.0.1＋Compas 2.16 后现有 10 项通过；加权外偏移和带洞外偏移测试主要为冒烟，不是独立 C++ 几何对照。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SS-BUILD | SS-BUILD-INNER / SS-BUILD-INNER-HOLES / SS-BUILD-OUTER | [原生内／外骨架](https://github.com/CGAL/cgal/blob/v6.2.1/Straight_skeleton_2/include/CGAL/create_straight_skeleton_2.h#L32-L157)；Python 简单及带孔内骨架可输出图或数组，外骨架有原生限幅和人工框 | 内部两项已绑定；原始外骨架缺口 |
| SS-BUILD-WEIGHTED | SS-BUILD-WEIGHTED-INNER / SS-BUILD-WEIGHTED-INNER-HOLES / SS-BUILD-WEIGHTED-OUTER | [原生加权建骨架](https://github.com/CGAL/cgal/blob/v6.2.1/Straight_skeleton_2/doc/Straight_skeleton_2/CGAL/create_weighted_straight_skeleton_2.h) 与用于偏移的内部实现不是同一公开入口 | 三种原始骨架输出未绑定 |
| SS-OFFSET | SS-OFFSET-INNER / SS-OFFSET-OUTER / SS-OFFSET-INNER-HOLES / SS-OFFSET-OUTER-HOLES | [原生偏移](https://github.com/CGAL/cgal/blob/v6.2.1/Straight_skeleton_2/doc/Straight_skeleton_2/CGAL/create_offset_polygons_2.h#L34-L155)；现接口用偏移距离符号区分内／外，外偏移不返回人工框，带洞保留轮廓层次 | 四项已有；按模式保留现有测试证据 |
| SS-OFFSET-WEIGHTED | SS-OFFSET-WEIGHTED-INNER / SS-OFFSET-WEIGHTED-OUTER / SS-OFFSET-WEIGHTED-INNER-HOLES / SS-OFFSET-WEIGHTED-OUTER-HOLES | [固定版本加权带洞偏移](https://github.com/CGAL/cgal/blob/v6.2.1/Straight_skeleton_2/include/CGAL/create_weighted_offset_polygons_from_polygon_with_holes_2.h#L37-L160)；外偏移实现反转洞方向但传入原权重顺序，非均匀权重必须先核对几何与边身份 | 简单内／外已绑定；带洞两项缺口，优先内偏移 |
| SS-OFFSET-REUSE | SS-OFFSET-REUSE-SKELETON | [原生从已有骨架切偏移](https://github.com/CGAL/cgal/blob/v6.2.1/Straight_skeleton_2/doc/Straight_skeleton_2/CGAL/create_offset_polygons_2.h#L6-L45)；Python 图或数组不等于可重用原生骨架 | 未绑定 |

## 直骨架挤出

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SS-EXTRUDE | SS-EXTRUDE-BOUNDED-UP / SS-EXTRUDE-INWARD-UNBOUNDED / SS-EXTRUDE-BOUNDED-DOWN | [固定版挤出实现](https://github.com/CGAL/cgal/blob/v6.2.1/Straight_skeleton_extrusion_2/include/CGAL/extrude_skeleton.h#L1000-L1048)支持正负最大高度。独立 CGAL 6.2.1 实跑同一 8×6 矩形，均匀权重 +1/−1/0 各输入正负高度，六组均返回闭合 8 顶点／12 面，Z 区间分别为 [0,1] 与 [−1,0]。已装 Python v1.0.1 同输入 `maximum_height=-1` 对向内为无界高度、对向外／竖直抛异常 | 向上限高与向内不设限已有；向下模式已提交 [Draft #23](https://github.com/SindreYang/sindre_cgal/pull/23) `623bb67`，用显式 `downward=True` 搭配有限正 `maximum_height`，不改变默认和旧 `None` 或非正数约定。隔离 Linux x64 CPython 3.12 实际编译链接并通过 24 项（14 新＋10 既有），验证三种斜率、水平底面、镜像、闭合朝向、孔环和旧调用。[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49174758519) Linux／Windows x64 CPython 3.12 已安装运行 **各 2,050 项通过**（含 14 项新用例） |

## 三维凸包

证据：[固定版官方全文](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/doc/Convex_hull_3/Convex_hull_3.txt)、[既有仓库检查](cgal-triangulation-hull-simplification-audit.md)。点集 Alpha Wrap、Nef 凸分解、凸体距离或 QP 半空间投影并不等同。[当前原生公共绑定](../src/point_geometry.cpp#L59-L110)已处理满三维凸包并返回原行号，[Python 入口](../src/sindre_cgal/point_geometry.py#L7-L21)明确要求张成体积；[现有测试](../tests/test_point_geometry.py)核原行号、重复点和几何边界，不是本轮独立 C++ 对照。旧专项表的缺口判断不能替代现行源码。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| CH3-STATIC | CH3-MESH-FULL / CH3-MESH-RANK01 / CH3-MESH-COPLANAR / CH3-RESULT-TYPED / CH3-INPUT-GRAPH / CH3-INDEXED-SOUP | [原生静态重载](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/doc/Convex_hull_3/CGAL/convex_hull_3.h#L3-L132)包括面图、类型分派、顶点图输入和索引面汤；[共面分支](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/include/CGAL/convex_hull_3.h#L418-L482)为投影二维轮廓及三角化，[官方 indexed 测试](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/test/Convex_hull_3/test_quickhull_indexed_triangle_set_3.cpp#L14-L58)覆盖点／线／三角／四面体及重复 | `CH3-MESH-FULL` 已直接调用原生并返回输入行三角面；项目现有满维入口不应再绑定一遍。3D 嵌入的低维、变体返回、输入面图和紧凑索引面汤直接重载仍未公开；2D 输入返回轮廓不是同一合同。独立固定版本 C++ indexed 重载确认共线输入 x=`[0,-1,2]` 返回 x=`[0,2]`、零面；改为 x=`[-1,0,2]` 才返回两极值，不能直接承诺任意行序下的共线极端点。[Draft #25](https://github.com/SindreYang/sindre_cgal/pull/25) `ab96797` 提供显式 `coplanar_hull_indices`，限嵌入 3D 的精确仿射秩 2，返回原始行号和一片开口三角面，体积入口保持原义。独立 CGAL 6.2.1 C++ 实跑斜平面矩形（含内部点、边点和重复点）得到 4 顶点／5 边／2 面／4 条边界，面积 `4√6`，确认不是闭合壳；精确源隔离 Linux CPython 3.12 实际编译并加载 `_point_geometry`，24 项全部通过（14 新＋10 旧）。[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49181006489) Windows / Linux x64 CPython 3.12 安装后各 **2,050 项通过**（含 14 项共面专项） |
| CH3-EXTREME | CH3-EXTREME-INDICES | [官方属性映射示例](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/examples/Convex_hull_3/extreme_indices_3.cpp#L24-L34)直接返回输入极值点索引 | 缺口；紧凑顶点数组不是原始索引 |
| CH3-CHECK | CH3-STRONG-CONVEX | [原生三维强凸性检查](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/include/CGAL/convexity_check_3.h#L72-L120) | 未公开原生等价入口 |
| CH3-DYNAMIC | CH3-DYNAMIC-DEL-FACE-GRAPH | [原生三维 Delaunay 插入、删除后提取凸包面图](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/doc/Convex_hull_3/Convex_hull_3.txt#L134-L155) | 未公开有状态更新；不重复封装静态 Delaunay 输出 |
| CH3-HALFSPACE | CH3-HALFSPACE-INTERIOR / CH3-HALFSPACE-DUAL / CH3-HALFSPACE-EXPLICIT-DUAL | [内部点线性规划](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/include/CGAL/Convex_hull_3/dual/halfspace_intersection_interior_point_3.h#L164-L190)与[两条半空间交路径](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/doc/Convex_hull_3/Convex_hull_3.txt#L102-L115)为不同能力 | 缺口；QP 最近点投影不生成交域边界 |
| CH3-INTERSECTION | CH3-INTERSECT-RANGE-GRAPH / CH3-INTERSECT-HIERARCHY | [原生凸集相交及可复用层级](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_3/include/CGAL/Convex_hull_3/do_intersect.h#L289-L321) | 缺口；区分一般网格边界相交、凸集距离与专用相交查询 |

## 二维多边形修复

证据：[CGAL 固定版本修复重载](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_repair/include/CGAL/Polygon_repair/repair.h#L45-L171)、[精确内核绑定](../src/planar_repair.cpp#L8-L17)、[Python 环修复](../src/sindre_cgal/planar_polygons.py#L29-L33)、[蝴蝶结及重复描边回归](../tests/test_planar_polygons.py#L38-L48)。已验证输入域的 Polygon_set_2 布尔与线段排列不替代原生修复。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| PR2-RING | PR2-RING-EVEN-ODD / PR2-RING-NON-ZERO | 单环按奇偶或非零绕数标面；已有自交蝴蝶结与同方向两次描边，重复平方奇偶为空、绕数结果面积为 1 | 两项已有直接原生入口；现有回归不是本轮独立对照 |
| PR2-REGION | PR2-REGION-EVEN-ODD / PR2-REGION-NON-ZERO | [单个带洞区域重载](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_repair/include/CGAL/Polygon_repair/repair.h#L65-L100) | 当前环修复不接受带洞结构，未直接公开 |
| PR2-MULTI | PR2-MULTI-EVEN-ODD / PR2-MULTI-NON-ZERO | [多区域及洞重载](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_repair/include/CGAL/Polygon_repair/repair.h#L102-L130)，奇偶以边界穿越翻转，不是面积阈值；固定版本的多区域非零绕数要求部件无自相交且绕向合法 | [Draft #27](https://github.com/SindreYang/sindre_cgal/pull/27) `90a38b4` 仅增加多轮廓奇偶，保留旧单环和非零入口。独立固定 CGAL 6.2.1 C++ 7/7（重叠、重复、共边、分离、洞、自交和重复描边）；16 项 Python 专测包括官方交叉多边形 WKT 的坐标重放与期望四区域。精确源隔离 Linux CPython 3.12 加载新 `_planar_polygons`，24 项通过（16 新＋8 旧）。[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49187248271) Windows / Linux x64 CPython 3.12 安装后各 **2,052 项通过**（含 16 项新增测试），多区域非零绕数仍未绑定 |
| PR2-COVER | PR2-MULTI-UNION / PR2-MULTI-INTERSECTION | [覆盖标记及判定](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon_repair/include/CGAL/Polygon_repair/repair.h#L133-L171)：个数 > 0 或等于部件总数；源码未提供容差面积阈值 | 暂不绑定，不能把未验证的自交部件交给覆盖规则 |

## 三维曲面细分

证据：[固定原生 preset](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/include/CGAL/Subdivision_method_3/subdivision_methods_3.h)、[原生细分模板](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/include/CGAL/Subdivision_method_3/subdivision_hosts_3.h#L47-L270)、[项目 C++](../src/subdivision.cpp)、[Python 接口](../src/sindre_cgal/subdivision.py)及[测试](../tests/test_subdivision.py)。上游部分面积／体积旧测试用同一已细分网格算两次，不当作独立原始几何对照。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SUB3-PQQ | SUB3-PQQ-SMOOTH-POLYGON / SUB3-PQQ-MIXED-RINGS / SUB3-PQQ-LINEAR | [Catmull–Clark preset 与线性选项](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/include/CGAL/Subdivision_method_3/subdivision_methods_3.h#L94-L151)；现有原生平滑支持定长和混合多边形，零步复制；线性掩码保持旧点并插入角点平均及边中点，不承诺任意非平面或凹面的曲面不变 | 前两模式已公开；[Draft #26](https://github.com/SindreYang/sindre_cgal/pull/26) `1185739` 增加原生线性可选项、旧默认及零步保留。独立 CGAL 6.2.1 C++ 实跑原／新网格：闭合立方体 26 点／24 四边面，面积 6→6、体积 1→1；开口混合三／四边面成 13 点／7 四边面，面积 1.5→1.5。精确源隔离 Linux CPython 3.12 加载新 `_subdivision`、用兼容 Compas 2.16.0，既有与新增合计 10 项通过。[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49187228833) Windows / Linux x64 CPython 3.12 安装后各 **2,040 项通过**（含 4 项新增线性细分测试） |
| SUB3-PTQ | SUB3-PTQ-SMOOTH-TRI / SUB3-PTQ-LINEAR | [Loop preset 与线性选项](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/include/CGAL/Subdivision_method_3/subdivision_methods_3.h#L165-L225)要求三角输入；现有共享转换不够严格，不能盲扩 | 平滑已有；线性未公开 |
| SUB3-DQQ | SUB3-DQQ-DOO-SABIN / SUB3-DQQ-OPEN-BOUNDARY | [原生 DQQ](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/include/CGAL/Subdivision_method_3/internal/subdivision_hosts_impl_3.h#L272-L392)包含开口边界处理，[官方开口用例](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/test/Subdivision_method_3/test_Subdivision_method_3.cpp#L142-L155)；输出面长不固定 | 两项未公开，未来不能假设全三角或全四边 |
| SUB3-SQRT3 | SUB3-SQRT3-TRI / SUB3-SQRT3-BORDER-PARITY | [原生 √3 preset](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/include/CGAL/Subdivision_method_3/subdivision_methods_3.h#L298-L345)有奇偶步边界行为，现状依赖同次多轮原生调用 | 三角入口已绑定；边界奇偶隐含，现有盒用例不覆盖，非独立无状态开关 |
| SUB3-MASK | SUB3-PQQ-CUSTOM-MASK / SUB3-PTQ-CUSTOM-MASK / SUB3-DQQ-CUSTOM-MASK / SUB3-SQRT3-CUSTOM-MASK | [原生四种自定义掩码 host](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/include/CGAL/Subdivision_method_3/subdivision_hosts_3.h#L47-L270)与[官方自定 Loop 示例](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/examples/Subdivision_method_3/Customized_subdivision.cpp#L19-L114)，不同于固定线性掩码 | 未公开；不承诺 Python 回调可安全跨原生类型 |
| SUB3-POINT-STORE | SUB3-EXTERNAL-POINT-MAP | [官方 √3 外部顶点映射用例](https://github.com/CGAL/cgal/blob/v6.2.1/Subdivision_method_3/test/Subdivision_method_3/test_Subdivision_method_3.cpp#L188-L217)；当前 NumPy 输入复制到项目网格 | 未公开外部映射；与普通数组输入分开 |

## 二维 Delaunay 网格（Mesh_2）

证据：[固定版手册](https://github.com/CGAL/cgal/blob/v6.2.1/Mesh_2/doc/Mesh_2/Mesh_2.txt)、[约束 conformer](https://github.com/CGAL/cgal/blob/v6.2.1/Mesh_2/include/CGAL/Triangulation_conformer_2.h)、[网格细化](https://github.com/CGAL/cgal/blob/v6.2.1/Mesh_2/include/CGAL/Delaunay_mesher_2.h)、[Lloyd](https://github.com/CGAL/cgal/blob/v6.2.1/Mesh_2/include/CGAL/lloyd_optimize_mesh_2.h)、[现有 Python 回归](../tests/test_triangulation.py)。不重复计入二维一般三角剖分。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| M2-CONFORMER | M2-CONF-DEL / M2-CONF-GAB / M2-CONF-STEP | v1.0.1 已安装轮包的 conforming Delaunay 只有旧入口；独立固定版 C++ 同一 4×4 方形与内点 (2,0.1)，Delaunay 5 点/4 有限面、Gabriel 判定为假；Gabriel 6 点/5 面、两项判定都为真 | Delaunay 已公开；[Draft #28](https://github.com/SindreYang/sindre_cgal/pull/28) `6ef6326` 新增 keyword-only Gabriel，默认仍为 Delaunay；精确代码隔离 Linux CPython 3.12 构建并加载 `_triangulation`，14 项通过（5 新＋9 旧），[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49194533322) Linux/Windows x64 CPython 3.12 安装后各 2,041 项通过（含 5 项新增）；分步有状态原生入口未公开 |
| M2-REFINE | M2-REF-SHAPE / M2-REF-SIZE / M2-REF-COMBINED | 现有 refined_delaunay_mesh 已传入最小角及边长（原生形状阈值为 sin²）；回归覆盖两者，不再重复绑定 | 已公开，现有回归非直接 C++ 同输入 |
| M2-DOMAINS | M2-REF-DOMAIN / M2-REF-STEP / M2-REF-CUSTOM-CRITERIA | 已标记多环域经 domain_is_initialized 传入细化，未公开显式纳入/排除种子、Delaunay_mesher_2 逐步接口或空间可变/自定义准则 | 域部分公开，另两项未公开 |
| M2-LLOYD | M2-OPT-LLOYD | 默认关闭；启用后固定最多 100 轮，内部合成域外种子并重新标记；无独立优化器及状态、时限、收敛、冻结控制 | 部分公开 |

## 曲面参数化（Surface_mesh_parameterization）

证据：[固定版手册](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_parameterization/doc/Surface_mesh_parameterization/Surface_mesh_parameterization.txt)、[ARAP 原生参数](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_parameterization/include/CGAL/Surface_mesh_parameterization/ARAP_parameterizer_3.h)、[官方测试](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_parameterization/test/Surface_mesh_parameterization/extensive_parameterization_test.cpp)、[固定边界绑定](../src/surface_uv.cpp)、[自由边界绑定](../src/surface_uv_arap.cpp)。Linux CPython 3.12 已装轮包 11 项公开参数化回归通过；不等于官方 mushroom/three_peaks/oni/nefertiti/fandisk/bear 案例全部移植或一致。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| UV-FIXED | UV-FIX-01 / UV-FIX-02 / UV-FIX-03 / UV-FIX-04 / UV-FIX-05 | MVC、Tutte、authalic、conformal 和共享默认弧长圆边界 | 已直接调用原生 |
| UV-BORDERS | UV-FIX-06 / UV-FIX-07 / UV-FIX-08 / UV-FIX-09 / UV-FIX-10 | 均匀圆、弧长方、均匀方、指定四个有序边界角点、迭代 authalic | 未公开 |
| UV-BORDERS | UV-FIX-10-ITERATIONS | [Iterative Authalic 的独立迭代上限](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_parameterization/include/CGAL/Surface_mesh_parameterization/Iterative_authalic_parameterizer_3.h#L1075-L1124)，默认 15；与 ARAP 的迭代控制不是同一算法参数 | 未公开；原生 Iterative Authalic 是独立算法，当前 `authalic` 绑定的是 Discrete Authalic，不能通过给现有接口增加迭代参数替代。固定源码的迭代实现对零次迭代存在越界读取，且每轮向 `std::cout` 无条件输出换行，无原生静音开关；暂不新增进程内绑定。仅源码证据，未作运行验收 |
| UV-FREE | UV-FREE-01 / UV-FREE-02 / UV-FREE-03 | LSCM 自动双点定标、ARAP 原生默认和显式指定双点 | 前两项公开；用户指定双点未公开 |
| UV-ARAP | UV-FREE-04 / UV-FREE-05 / UV-FREE-06 | λ、迭代上限、容差。固定版 Eigen 3.4 独立 C++ 非平面扇形，λ=0、1、1000 均成功，第三与第一径向 UV 边平方比约 2.344/2.312/2.320，差异不是刚体或单一统一缩放 | 原默认 λ1000/50次/1e-6 保留；[Draft #29](https://github.com/SindreYang/sindre_cgal/pull/29) `be4a41e` 单独增加 λ；精确隔离 Linux CPython 3.12 构建加载 `_surface_uv`，24 项通过（13 新＋11 旧），[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49194540299) Linux/Windows x64 CPython 3.12 安装后各 2,049 项通过（含 13 项新增），另两项未公开 |
| UV-SEAMS | UV-SEAM-01 / UV-SEAM-02 | 现有 cut_mesh_seams 实体化并提供行号映射，可接普通圆盘参数化；不等价于原生虚拟 Seam_mesh 同次返回逐角 UV | 组合已存在：安装轮包四面体切缝 4→5 行、环面 30→42 行后接 MVC，输出正定向 UV，映射保留原面行；直接虚拟接缝未公开 |
| UV-ORBIFOLD | UV-ORBI-01 / UV-ORBI-02 | 球面 orbifold 四种锥点配置（此处按一个模式族计），连接锥点的最短路径接缝 | 未公开 |
| UV-ORBIFOLD | UV-ORBI-03 | [内部权重](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_parameterization/include/CGAL/Surface_mesh_parameterization/orbifold_enums.h#L26-L31)与[原生构造](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_parameterization/include/CGAL/Surface_mesh_parameterization/Orbifold_Tutte_parameterizer_3.h#L1004-L1012)：默认余切权重，可选均值权重；不等同独立的二维均值坐标算法 | 未公开；此权重属于独立 Orbifold 原生算法。该算法需要 `Seam_mesh` 与切缝侧锥点映射，类型 I–III 用 4 个切缝侧描述符，类型 IV 用 6 个；现有每个输入顶点返回一行 UV 的接口不能表达切缝两侧，需单独设计映射及返回合同。仅源码证据，未作运行验收 |
| UV-CHECKS | UV-DIAG-01 / UV-DIAG-02 | 局部反转/退化诊断与 ARAP 简单边界拒绝；独立的原生失真诊断非同一用途 | 前者现有包装；后者未公开 |

## 曲面网格分割（Surface_mesh_segmentation）

证据：[固定版原生 SDF 与标签合同](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_segmentation/include/CGAL/mesh_segmentation.h)、[本库原生绑定](../src/mesh_segmentation.cpp)、[Python 入口](../src/sindre_cgal/segmentation.py)、[现有回归](../tests/test_mesh_segmentation.py)。另外用原样官方 `cactus.off` 620V/1,236F（两侧均不使用颜色属性），已装 Linux v1.0.1 与独立固定 CGAL 6.2.1 C++ Surface_mesh 对照：1,236 个原始及归一化 SDF 值逐面完全一致，按首次出现规范化标签后 1,236 个标签全一致，三个段各含 96／357／783 个面。该对照不检验新簇 ID，也不等于所有官方夹具。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SMS-SDF | SMS-SDF-RAW / SMS-SDF-NORMALIZED / SMS-SDF-SAMPLING | 原始 SDF（无击中为 −1），后处理归一化值，公开采样射线数与锥角；四面体实跑覆盖有限原值和归一化范围，仍未覆盖未命中；另在原官例试过 13 条射线及 90° 锥角，实测改变原始值 | 已直接绑定，部分回归 |
| SMS-POST | SMS-SDF-POSTPROCESS-EXTERNAL | 原生对调用者提供的原始面值处理 −1、平滑及归一化，现有 get_shape_diameter 内部后处理不等价于独立函数 | 未公开 |
| SMS-SEG | SMS-SEGMENT-REUSE / SMS-SEGMENT-AUTOMATIC / SMS-SEGMENT-CLUSTER-IDS | 重用已归一化面值、默认先求SDF再切分，两者现有；独立 CGAL 6.2.1 C++ 对两个不相连合法三角、相同 SDF、k=1：连通切分返回2段 [0,1]；cluster ID 返回1簇 [0,0]，允许同簇跨部件。不承诺所有 ID 有面 | 前两者已公开，[Draft #30](https://github.com/SindreYang/sindre_cgal/pull/30) `fb381e8` 仅增加显式簇 ID，旧五参数和默认连通切分不变；精确隔离 Linux CPython 3.12 构建加载 `_mesh_segmentation`，10 项通过（4 新＋6 旧），[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49194501961) Windows / Linux x64 CPython 3.12 安装后各 2,040 项通过 |
| SMS-TEMPLATE | SMS-SDF-SLOW | 原生编译期慢模式在上游手册中隐藏。记作审计观察，不把它计作公开算法缺口 | 非默认、低优先级 |
| SMS-INPUT-RISK | — | 已装 v1.0.1 对常量 SDF 且 k=2 超时；独立固定版 C++ release 构建在常量 .5、k=2 两断开三角同样 4 秒超时。K-means++ 要求还有非零剩余距离质量；应另行验证输入防护，不改默认标签算法或把此缺陷混进新选择项 | 已复现；[堆叠 Draft #31](https://github.com/SindreYang/sindre_cgal/pull/31) `57b3a8f` 在送入 CGAL 前按原生对数变换后的不同分数数目快速拒绝，不改有效输入和簇数；精确 Linux CPython 3.12 隔离实编加载 13/13（3 新＋10 旧），含子进程超时保护用例；尚未取得生产轮包证据 |

## 二维正则布尔（Boolean_set_operations_2）

证据：[固定版手册](https://github.com/CGAL/cgal/blob/v6.2.1/Boolean_set_operations_2/doc/Boolean_set_operations_2/Boolean_set_operations_2.txt)、[原生集合对象及关系](https://github.com/CGAL/cgal/blob/v6.2.1/Boolean_set_operations_2/include/CGAL/Boolean_set_operations_2/Gps_on_surface_base_2.h)、[本库绑定](../src/planar_polygons.cpp)、[既有回归](../tests/test_planar_polygons.py)。这里是已有效化区域的正则集合，不是无效轮廓修复，也不返回仅点或边的零面积集合。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| BSO2-BOOL | BSO2-LINEAR-UNION / BSO2-LINEAR-INTERSECTION / BSO2-LINEAR-DIFFERENCE / BSO2-LINEAR-XOR | 直边有界区域并、交、差、异或，均已有直接原生操作 | 已公开，不重复实现 |
| BSO2-REGIONS | BSO2-LINEAR-MULTICOMPONENT / BSO2-LINEAR-HOLES / BSO2-LINEAR-COMPLEMENT | 左右多分量与孔洞通过原生 join 形成操作数；当前输出拒绝无界，Nef 补集不等价 | 多分量、有洞已公开；本入口无正则补集 |
| BSO2-RELATION | BSO2-POINT-RELATION / BSO2-SET-RELATION | 原生相对集合侧的点三态与集合集合的内部交叠/只接触/分离；Nef bool 包含或排列 locate 不等价，正面积相交能部分组合 | [Draft #33](https://github.com/SindreYang/sindre_cgal/pull/33) `93c8d7a` 新增点三态，[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49200530500) Linux/Windows x64 CPython 3.12 安装后各 2,044 项通过（含 8 项新增）；隔离 Linux CPython 3.12 精确编译并加载，16 项通过（8 新＋8 旧）；固定 CGAL 6.2.1 C++ 对外环、孔、旁接矩形的七点验证为 [1,-1,0,1,0,0,-1]（共边合并后为内部）；空集全 −1，无界全集全 +1 仅为上游证据；集合三态未公开 |
| BSO2-BATCH | BSO2-AGGREGATE-UNION / BSO2-AGGREGATE-INTERSECTION | 原生范围并/交不同于在包装层反复调用双参 | 范围策略未公开；普通组合可实现 |
| BSO2-MORE | BSO2-DISJOINT-INSERT / BSO2-STATEFUL-SET / BSO2-CURVED-BOOLEAN | 无交插入、持久集合、曲边 traits 布尔；现有圆弧排列不对应面域布尔 | 未公开 |

## 自然邻居与插值（Interpolation）

证据：[固定版手册](https://github.com/CGAL/cgal/blob/v6.2.1/Interpolation/doc/Interpolation/Interpolation.txt)、[原生各插值函数](https://github.com/CGAL/cgal/blob/v6.2.1/Interpolation/include/CGAL/interpolation_functions.h)、[样例](https://github.com/CGAL/cgal/blob/v6.2.1/Interpolation/examples/Interpolation/interpolation_2.cpp)、[本库原生邻域](../src/interpolation_2.cpp)、[公开 API 与回归](../tests/test_interpolation_2.py)。不把固定多边形重心坐标算作散点插值。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| INTP-NATURAL | INTP-NN-RAW / INTP-NN-HULL / INTP-NN-OUTSIDE | EPECK 二维 Delaunay 自然邻居，按查询返回 CSR、权重及原站点行；支持站点/凸包边，外部 CSR 空、插值 NaN、不外推 | 已直接使用原生邻域，权重输出为归一化 float64 |
| INTP-WEIGHTED | INTP-RN-POWER | 加权站点 power 几何和隐藏站点，不等于无权自然邻居 | 未公开 |
| INTP-SURFACE | INTP-SURF-NN / INTP-SURF-NEIGHBORS | 曲面采样的切平面 Voronoi 截面，既可求权重也可只求邻居 | 未公开 |
| INTP-VALUES | INTP-LINEAR / INTP-QUADRATIC / INTP-SIBSON / INTP-SIBSON-SQUARE / INTP-FARIN | 线性当前使用 NumPy 加权，可标量/多通道；二维二次、Sibson C1（普通与平方距离）、Farin C1 均需梯度，不把二次精度称作 C1 | 线性已有（组合），[Draft #32](https://github.com/SindreYang/sindre_cgal/pull/32) `5cfb6d6` 新增原生二次（标量、显式梯度），[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49200520718) Linux/Windows x64 CPython 3.12 安装后各通过 2,048 项（含 12 项新增）；隔离 Linux CPython 3.12 精确编译并加载，22 项通过（12 新＋10 旧）；固定版 CGAL 精确算术 4 个合法点（两内部、边、站点）与输入二次多项式严格一致，外点无权重。例如 (1.25,.75) 线性约14.907945、二次10.0625，后者与解析值一致；C1 尚未公开 |
| INTP-GRAD | INTP-GRADIENT-NN / INTP-GRADIENT-RN | 无权及规则邻居的 Sibson 梯度拟合 | 未公开 |

## 简单多边形（Polygon）

证据：[Polygon_2 原生谓词及极点](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon/include/CGAL/Polygon_2.h#L320-L435)、[绕向等式](https://github.com/CGAL/cgal/blob/v6.2.1/Polygon/include/CGAL/Polygon_2/Polygon_2_algorithms_impl.h#L320-L342)、[本库谓词](../src/polygon_queries.cpp)、[既有回归](../tests/test_polygon_queries.py)。通过真正安装的 v1.0.1 Linux CPython 3.12 运行 21 项既有测试。纯容器修改、迭代器包装、流式 I/O 不作为算法扩张目标。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| P2-PROPERTY | P2-SIMPLE / P2-CONVEX / P2-SIGNED-AREA / P2-ORIENTATION | get_polygon_properties 直接调用谓词；非简单环安全返回 false/false/None/None，不进入无效原生合同 | 已公开 |
| P2-SIDE | P2-BOUNDED-SIDE / P2-ORIENTED-SIDE | 独立 CGAL 6.2.1 C++ 凹多边形五点测试，默认有界侧在顺逆绕向均为 [1,-1,0,0,-1]，定向侧逆绕向反号，边与点仍为0。与有孔多区域集合的成员关系独立 | 有界侧已公开；[Draft #34](https://github.com/SindreYang/sindre_cgal/pull/34) `6c960f4` 显式定向侧，[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49200539180) Linux/Windows x64 CPython 3.12 安装后各通过 2,041 项（含 5 项新增）；隔离 Linux CPython 3.12 精确编译并加载，26 项通过（5 新＋21 旧，含官方凹环示例重放） |
| P2-EXTREMES | P2-LEFT-VERTEX / P2-RIGHT-VERTEX / P2-TOP-VERTEX / P2-BOTTOM-VERTEX / P2-BBOX | 上游极点有稳定 tie 合同，不只返回坐标；普通 float64 边界盒可直接 NumPy min/max | 极点行索引未公开；盒不重复封装 |
| P2-OTHER | P2-CYCLIC-EQUALITY / P2-PROJECTED-TRAITS | 循环旋转同序等价不等于任意几何区域等价；投影 traits 可把平面谓词应用到 3D 点并保留其源行 | 未公开；不承诺通用三维多边形 |


## 二维广义重心坐标

证据：[固定版原生头](https://github.com/CGAL/cgal/tree/v6.2.1/Barycentric_coordinates_2/include/CGAL/Barycentric_coordinates_2)、[原生入口](../src/polygon_barycentric_2.cpp)、[Python](../src/sindre_cgal/interpolation.py)、[回归](../tests/test_polygon_barycentric_2.py)。此节不是 Delaunay 自然邻域权重。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| BC2-FORMULA | BC2-MVC / BC2-WACHSPRESS / BC2-DISCRETE-HARMONIC | 归一化的均值、Wachspress、离散调和；MVC 可用简单凹环，另两个要求严格凸，反绕向恢复原顶点列 | 已公开，现有回归 |
| BC2-POLICY | BC2-PRECISE-EDGE / BC2-FAST-EDGE / BC2-PRECISE-UNCHECKED / BC2-FAST-UNCHECKED | 现入口固定 PRECISE_WITH_EDGE_CASES；线性快速策略在贴边点不与精确策略等价，无边界检查策略为不同前置条件 | 精确带边界已公开；[Draft #35](https://github.com/SindreYang/sindre_cgal/pull/35) `2fabc258` 增加原生 `policy='fast'`、默认不变，隔离 Linux 精确编译加载 18/18（7 新＋11 旧）；[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49207982116) Linux/Windows x64 CPython 3.12 安装后各 2,043 项通过（7 新）；无检查模式仍未公开 |
| BC2-EVAL | BC2-RAW-WEIGHTS / BC2-EXTERIOR | 原生未归一化权重及部分公式的有符号外推各有独立合同；边界归一化有特殊语义，本库外点统一 NaN | 未公开，不改变 NaN 默认 |
| BC2-STANDALONE | BC2-SEGMENT / BC2-TRIANGLE / BC2-BOUNDARY | 原生线段、三角形和专用边界入口；线段与三角形可有符号外推，不能由已有多边形批量接口宣称支持 | 未公开 |
| BC2-HARMONIC | BC2-DELAUNAY-DOMAIN / BC2-HARMONIC-POINT / BC2-HARMONIC-INDEX / BC2-HARMONIC-ALL | 约束网格域及有限元调和坐标，分别查域内位置、节点、所有节点；不是 Discrete_harmonic | 未公开 |

## 二维多边形分区

证据：[固定版 Partition_2](https://github.com/CGAL/cgal/tree/v6.2.1/Partition_2)、[原生入口](../src/polygon_partition.cpp)、[Python](../src/sindre_cgal/planar_polygons.py)、[回归](../tests/test_polygon_partition.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| PAR-SOLVE | PAR-Y-MONO / PAR-CONVEX-HM / PAR-CONVEX-GREENE / PAR-CONVEX-OPT | y 单调、Hertel–Mehlhorn 近似凸、Greene 近似凸、最优凸分解；默认近似凸；现测两种输入绕向 | 全部已公开，不重复封装 |
| PAR-CHECK | PAR-CHECK-GENERAL / PAR-CHECK-CONVEX / PAR-CHECK-Y-MONO | 上游验证调用者提供的分片；本库只用普通验证检查自己的算法输出 | 独立验证未公开 |
| PAR-PREDICATE | PAR-IS-Y-MONO | 直接判断单环是否 y 单调，无须分区再推断 | [Draft #36](https://github.com/SindreYang/sindre_cgal/pull/36) `f8c260b` 新增，不改既有分区；固定 CGAL C++ EPECK 同输入凹口 0／1 与 Python 一致，隔离 Linux 精确编译加载 19/19（7 新＋12 旧）；[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49208063453) Linux/Windows x64 CPython 3.12 安装后各 2,043 项通过（7 新） |

## 二维可见域

证据：[固定版 Visibility_2](https://github.com/CGAL/cgal/tree/v6.2.1/Visibility_2)、[原生入口](../src/planar_visibility.cpp)、[Python](../src/sindre_cgal/planar_polygons.py)、[回归](../tests/test_planar_visibility.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| VIS-STRATEGY | VIS-TRIANGULAR / VIS-ROTATIONAL / VIS-SIMPLE | 三角展开、旋转扫描均支持带孔域；Joe–Simpson 仅简单无孔域；现建 CDT 后三角展开 | 三角展开已公开；[Draft #37](https://github.com/SindreYang/sindre_cgal/pull/37) `ceb44b7` 新增另外两种原生策略，默认、正则化及原 CCW 单环不变；隔离 Linux CPython 3.12 精确编译加载 24/24（14 新＋10 旧），凹环、带孔及边界视点与默认策略对照，[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49208094339) Linux/Windows x64 CPython 3.12 安装后各 2,050 项通过（14 新） |
| VIS-QUERY | VIS-INTERIOR / VIS-EDGE / VIS-VERTEX | 面内、边内部、普通顶点由合法境内半边确定查询侧，现有用例含外界及孔边界 | 已公开 |
| VIS-CONTRACT | VIS-NEEDLES / VIS-SECTOR / VIS-REUSE | 非正则化结果可含低维分支；多重关连顶点需选入射半边扇区；可保留原生求解器多次查询，而本库每次重建 | 未公开；不能伪装为现有 CCW 单环返回 |


## 二维 Minkowski 和与圆角偏移

证据：[固定版 Minkowski_sum_2](https://github.com/CGAL/cgal/tree/v6.2.1/Minkowski_sum_2)、[Minkowski 原生接口](../src/minkowski_2.cpp)、[圆角偏移原生接口](../src/rounded_offsets_2.cpp)、[加法回归](../tests/test_minkowski_sum.py)、[偏移回归](../tests/test_rounded_offsets_2.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| MS2-CONVOLUTION | MS2-REDUCED / MS2-FULL | 简化卷积是现有原生入口，测试含凹环及孔；完整卷积为无孔简单输入的独立策略 | 简化卷积已公开；[Draft #38](https://github.com/SindreYang/sindre_cgal/pull/38) `e0f95d9` 增加无孔完整卷积，默认不变；隔离 Linux CPython 3.12 精确编译加载 11/11（5 新＋6 旧，顺逆凹环结果做 XOR 区域比较）；[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49214621540) Linux/Windows x64 CPython 3.12 安装后各 2,041 项通过（5 新） |
| MS2-DECOMPOSITION | MS2-NOP / MS2-OPTIMAL / MS2-HM / MS2-GREENE / MS2-ANGLE-BISECTOR / MS2-VERTICAL / MS2-TRIANGULATION / MS2-HYBRID-DECOMP | 七种分解／无分解策略及两输入可用不同策略；无分解要求凸形，竖直及三角剖分可处理孔。不能用现有单独的分区谓词或分区结果宣称覆盖 | 未公开 |
| MS2-APPROX | MS2-APPROX-OFFSET / MS2-APPROX-INSET | 误差有界的原生圆角外移和内缩；测试含圆弧、孔或内缩分裂。与直骨架不同 | 已公开 |
| MS2-EXACT | MS2-EXACT-OFFSET / MS2-EXACT-INSET / MS2-DECOMP-OFFSET | 精确圆锥曲线特征的外移、内缩；可在外移中给出凸分解策略的独立重载 | 未公开，不能用浮点近似替代 |

## 二维拓扑保留折线简化

证据：[固定版 Polyline_simplification_2](https://github.com/CGAL/cgal/tree/v6.2.1/Polyline_simplification_2)、[原生接口](../src/planar_polyline_simplification.cpp)、[回归](../tests/test_planar_polyline_simplification.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| PLS-DOMAIN | PLS-NETWORK / PLS-SINGLE / PLS-HOLED / PLS-SELECT | 共享 CDT 的多开闭折线、单条等价路径、多边形带孔分组、只简化共享 CDT 中指定约束 | 前两者已公开；混合输入不验证外环与孔关系，后两者未公开 |
| PLS-PRIORITY | PLS-COST-DIST / PLS-COST-SCALED / PLS-COST-HYBRID | 原生平方距离与两种考虑邻近约束的缩放代价 | 仅平方距离已公开 |
| PLS-STOP | PLS-STOP-DIST / PLS-STOP-COUNT / PLS-STOP-RATIO | 严格超过物理容差平方时停止；另外两种计共享三角网顶点而不是单条输出顶点数 | 容差停止已公开；[Draft #39](https://github.com/SindreYang/sindre_cgal/pull/39) `0142978` 新增全网顶点目标，与原容差任一先到即停止；隔离 Linux CPython 3.12 精确编译加载 19/19（8 新＋11 旧）；[生产轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49214650581) Linux/Windows x64 CPython 3.12 安装后各 2,044 项通过（8 新）；比例未公开 |
| PLS-STATE | PLS-HISTORY | 原生保留被移除点供同一对象后续简化，当前封装每次重建 | 未公开 |

## 连续 Fréchet 距离

证据：[固定版 Frechet_distance](https://github.com/CGAL/cgal/tree/v6.2.1/Frechet_distance)、[原生接口](../src/frechet_distance.cpp)、[回归](../tests/test_frechet_distance.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| FRC-FIXED-DIM | FRC-DECIDE-2 / FRC-DECIDE-3 / FRC-INTERVAL-2 / FRC-INTERVAL-3 | 二／三维连续欧氏阈值判定与保证区间；覆盖平移、反向、曲线内点次序、重复点及单点 | 已公开 |
| FRC-ANY-DIM | FRC-DECIDE-ND / FRC-INTERVAL-ND | 原生 traits_d 需要编译期固定维数，不是运行时任意维；不以现有 2D／3D 入口充数 | 未公开 |
| FRC-QUERY | FRC-NEIGHBOR-SEQ / FRC-NEIGHBOR-PAR | 可复用原生邻居索引返回不超过阈值的原曲线编号；上游严格距离判定的反向剔除会保留阈值等号，验证时单列；并行策略需独立 TBB 构建评估 | 未公开 |


## 二维像素网格舍入

证据：[固定版 Snap_rounding_2](https://github.com/CGAL/cgal/tree/v6.2.1/Snap_rounding_2)、[原生](../src/snap_rounding.cpp)、[Python](../src/sindre_cgal/planar_segments.py)、[回归](../tests/test_planar_segments.py)。不同于三维曲面自交修复。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SR2-ALGORITHM | SR2-STANDARD / SR2-ITERATED | 普通及迭代 snap rounding，默认迭代，保留每条输入线段的折线顺序 | 已公开 |
| SR2-OUTPUT | SR2-INTEGER-GRID | 原生有符号像素索引，像素中心可按 (index + 0.5) × pitch 恢复 | [Draft #40](https://github.com/SindreYang/sindre_cgal/pull/40) `7270bcf` 新增 int64 显式选项，默认仍是物理坐标；隔离 Linux CPython 3.12 精确编译加载 17/17（2 新＋15 旧）；[双平台](https://github.com/SindreYang/sindre_cgal/actions/runs/49218272791) Linux/Windows x64 CPython 3.12 安装后各 2,038 项通过（2 新） |
| SR2-PERF | SR2-KD-TREE-COUNT | 原生仅调空间索引加速结构数目，不能当作另一个几何算法 | 未公开，不为补数量增加选项 |

## 二维曲线扫描

证据：[固定版 Surface_sweep_2](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_sweep_2/include/CGAL/Surface_sweep_2_algorithms.h)、[原生](../src/segment_sweep.cpp)、[Python](../src/sindre_cgal/planar_segments.py)、[回归](../tests/test_planar_segments.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SW2-SEGMENTS-TEST | SW2-INTERSECT-INTERIOR / SW2-INTERSECT-SHARED | 线段内部交叉原生谓词；计入共享端点是包装层对同一合同的模式 | 已公开 |
| SW2-SEGMENTS-PARTS | SW2-EVENTS / SW2-EVENTS-ENDPOINTS / SW2-SPLIT-UNIQUE / SW2-SPLIT-MULTIPLICITY | 交点是否含输入端点、切分段是否保留重叠重数；有穿越、T 接、重叠用例 | 已公开 |
| SW2-CURVES | SW2-CURVE-PREDICATE / SW2-CURVE-EVENTS / SW2-CURVE-SPLIT | 圆弧等曲线 traits 的直接扫掠；现有圆排列导出的是 DCEL 且会折叠重叠；成对求交也不等价 | 未公开；需确定曲线输出合同，无重复绑定 |

## 三维 Minkowski 和

证据：[固定版 Minkowski_sum_3](https://github.com/CGAL/cgal/tree/v6.2.1/Minkowski_sum_3)、[原生](../src/minkowski_sum_3.cpp)、[Python](../src/sindre_cgal/solid_minkowski.py)、[回归](../tests/test_solid_minkowski.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| MS3-CLOSED | MS3-CLOSED-CONVEX / MS3-CLOSED-NONCONVEX | 闭合单壳有界实体；测试含体积、边界、凹槽保留和两操作数顺序 | 已公开 |
| MS3-MARKS | MS3-OPEN-SOLID / MS3-POINT-FEATURE / MS3-EDGE-FEATURE / MS3-FACET-FEATURE / MS3-SURFACE-FEATURE | 有界且标记可控的 Nef 实体或低维输入，面限制凸且无孔。同平面标记要求一致；现有 SpatialNefSet 采用扩展核，而上游对扩展核会警告并返回输入，不能简单接入 | 未公开，不承诺无界运算 |
| MS3-OUTPUT | MS3-MULTISHELL | 原生 Nef 可表达空腔或多壳，现有转换拒绝非单壳；扫掠路径示例只组合线段与实体，不另计 | 未公开 |

## 二维凸包

证据：[固定版 Convex_hull_2](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_2/doc/Convex_hull_2/Convex_hull_2.txt)、[仓库现有审计](cgal-triangulation-hull-simplification-audit.md)。Delaunay 边界不等于同合同，普通凸性允许共线，不算强凸谓词。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| CH2-EXTREMES | CH2-AUTO / CH2-BYKAT / CH2-AKL / CH2-GRAHAM / CH2-JARVIS / CH2-EDDY | 极点环结果同类，选择迭代器依赖的原生默认或显式算法是不同模式，不是六个不同输出 | [Draft #41](https://github.com/SindreYang/sindre_cgal/pull/41) `c8e0c39` 仅增加默认原生凸包，CCW 顺序、稳定原始点索引及退化输入；隔离 Linux CPython 3.12 精确编译加载 28/28（7 新＋21 旧），[双平台](https://github.com/SindreYang/sindre_cgal/actions/runs/49218387011) Linux/Windows x64 CPython 3.12 安装后各 2,043 项通过（7 新）；其余显式策略未公开 |
| CH2-ORDERED | CH2-MELKMAN / CH2-LOWER / CH2-UPPER / CH2-JARVIS-ARC / CH2-GRAHAM-SCAN | 有序简单折线、上下凸链、指定极点间包络弧、Graham–Andrew 有序扫描 | 未公开 |
| CH2-CHECK | CH2-DIRECTIONAL / CH2-CCW-STRONG / CH2-CW-STRONG | N/S/E/W 作为一组方向极点语义；严格逆时针、顺时针强凸不同于普通凸性 | 未公开 |


## 二维包络

证据：[固定版 Envelope_2](https://github.com/CGAL/cgal/blob/v6.2.1/Envelope_2/doc/Envelope_2/Envelope_2.txt)、[原生](../src/segment_envelope.cpp)、[Python](../src/sindre_cgal/segment_envelope.py)、[回归](../tests/test_segment_envelope.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| ENV2-LINEAR | ENV2-SEG-LOW / ENV2-SEG-UP / ENV2-SOURCE-TIES | 原生线段上下包络含竖直事件，区间和顶点提供并列源索引；有交叉、重合、间隔测试 | 已公开 |
| ENV2-CURVED | ENV2-XYMON-CURVED / ENV2-GENERAL-LOW / ENV2-GENERAL-UP | 非线段 x 单调曲线 traits，以及先拆成单调段后求一般曲线上下包络 | 未公开，不能由线段封装冒充 |
| ENV2-DOMAIN | ENV2-DIAGRAM-FULL / ENV2-UNBOUNDED | 有限及无界空胞、直线或射线获胜片段。现有只输出非空有限区间，可组合重建有限空区间，但不等于完整图或无界输入 | 未公开，不重复包装有限空区间 |

## 三维包络

证据：[固定版 Envelope_3](https://github.com/CGAL/cgal/tree/v6.2.1/Envelope_3)、[原生](../src/triangle_envelope.cpp)、[Python](../src/sindre_cgal/triangle_envelope.py)、[回归](../tests/test_triangle_envelope.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| ENV3-TRIANGLES | ENV3-TRI-LOWER / ENV3-TRI-UPPER / ENV3-PROJECTED-DCEL / ENV3-CELL-QUERY | 三角片上下包络、投影邻接和孔/外部状态、单点查询返回维度及并列源；有随机对照、孔及仅顶点相触回归 | 已公开 |
| ENV3-PROVENANCE | ENV3-VERTEX-SOURCES | 上游从各投影顶点取得源面，现有逐点查询可得，不支持一次导出全部顶点源索引 | [Draft #42](https://github.com/SindreYang/sindre_cgal/pull/42) `81ad83c` 新增按投影顶点固定顺序导出 CSR 源索引，不改原投影返回值；隔离 Linux CPython 3.12 精确编译加载 16/16（2 新＋14 旧），[双平台](https://github.com/SindreYang/sindre_cgal/actions/runs/49222629631) Linux/Windows x64 CPython 3.12 安装后各 2,038 项通过（2 新） |
| ENV3-TRAITS | ENV3-VERTICAL-TRI / ENV3-SPHERE-LOWER / ENV3-SPHERE-UPPER / ENV3-PREDECOMPOSED | 垂直三角片、球面上下包络／圆锥曲线 traits 与预分解 XY 单调输入。当前拒绝垂直片，不能沿用现有高度查询；现有非垂直三角片天然单调不代表显式预分解 API | 未公开，先做类型与查询合同对照 |

## 二维 Nef 集合

证据：[固定版 Nef_2](https://github.com/CGAL/cgal/blob/v6.2.1/Nef_2/doc/Nef_2/CGAL/Nef_polyhedron_2.h)、[原生](../src/planar_nef.cpp)、[Python](../src/sindre_cgal/planar_nef.py)、[回归](../tests/test_planar_nef.py)。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| N2-INPUT | N2-POLY-CLOSED / N2-POLY-OPEN / N2-HALF-CLOSED / N2-HALF-OPEN | 简单多边形、精确无界半平面，开闭边界可选 | 已公开 |
| N2-BOOLEAN | N2-INTERSECTION / N2-UNION / N2-DIFFERENCE / N2-XOR / N2-COMPLEMENT | 保留接触点／边等低维结果、无界集合，非二维正则布尔 | 已公开 |
| N2-TOPO | N2-INTERIOR / N2-CLOSURE / N2-BOUNDARY / N2-CONTAINS / N2-REGULARIZATION | 前四项原生可用；正则化等同 interior().closure()，无须另开重复封装 | 前四已公开，末项可组合 |
| N2-BUILD | N2-EMPTY / N2-PLANE / N2-POINT / N2-SEGMENT / N2-MULTIPOLYGON / N2-MULTIPOLYLINE | 空集及全集可由组合产生却没有直接入口或精确状态谓词；点/线段可由布尔得到；多个轮廓上游区分 Polygon 与 Polylines 标签，不称并集或奇偶 | 直接公开合同待补，不把低维 Boolean 输出当直接构造 |
| N2-STATE | N2-EMPTY-QUERY / N2-PLANE-QUERY / N2-EQUALITY / N2-INCLUSION | 精确空/全集谓词、集合相等、包含（含严格、非严格及方向）是独立公开接口 | [Draft #43](https://github.com/SindreYang/sindre_cgal/pull/43) `82c6868` 新增精确空集／全集谓词，隔离 Linux CPython 3.12 精确编译加载 14/14（4 新＋10 旧），涵盖孤立点及边、开闭半平面，不用抽样点推断；集合相等和包含仍未公开，[双平台](https://github.com/SindreYang/sindre_cgal/actions/runs/49222680601) Linux/Windows x64 CPython 3.12 安装后各 2,040 项通过（4 新） |
| N2-QUERY | N2-LOCATE / N2-RAY / N2-RAY-BOUNDARY / N2-EXPLORER | 拓扑位置、沿射线命中集合/边界与拓扑探索各是独立输出合同；contains 内部点定位不等价 | 未公开 |


## 矩阵搜索

完整公开算法参考：[固定版 Matrix_search](https://github.com/CGAL/cgal/tree/v6.2.1/Matrix_search/doc/Matrix_search)。原生 [sorted_pair_sums.cpp](../src/sorted_pair_sums.cpp)、[Python](../src/sindre_cgal/sorted_pair_sums.py)、[回归](../tests/test_sorted_pair_sums.py)。官方两算法的适配器、traits 与类型不计为算法。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| MX-ROW | MX-MONOTONE-ROWS | 全单调矩阵逐行极值（并列选最左）；比较器归入同一 traits 模式，不强行做 Python 回调 | 未公开 |
| MX-SEARCH | MX-SORTED-GENERAL / MX-SORTED-PAIR-SUM | 原生通用有序矩阵族满足单调谓词的最小值；现有单一隐式配对和矩阵为受限入口，按精确二进制有理值和稳定源索引返回。源码测试含 Fraction 参照、矩形及溢出 | 通用未公开；配对和已公开 |

## D 维盒相交

完整公开算法参考：[固定版 Box_intersection_d](https://github.com/CGAL/cgal/blob/v6.2.1/Box_intersection_d/doc/Box_intersection_d/CGAL/box_intersection_d.h)。[原生](../src/box_intersection.cpp)、[Python](../src/sindre_cgal/box_intersection.py)、[回归](../tests/test_box_intersection.py)。不把类型、traits、ID 和回调形式另计算法；本库用确定顺序的原始索引对输出。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| BXI-SWEEP | BXI-SWEEP-SELF / BXI-SWEEP-CROSS / BXI-CLOSED / BXI-HALF-OPEN / BXI-DIM-1-4 | 原生顺序扫描的单范围和双范围、闭合和半开、1–4维；回归包含整数网格参照、接触、退化、极值、空输入 | 已公开 |
| BXI-DOMAIN | BXI-DIM-HIGH / BXI-COMPLETE-TWO-RANGES | 固定编译维度可继续实例化；原生 COMPLETE 两范围以相同 ID 集解释，本库相同数组显式传入仍是两个集合 | 未公开，不误标 |
| BXI-BASELINE | BXI-ALL-PAIRS-SELF / BXI-ALL-PAIRS-CROSS | 上游全对照参考实现，不是当前高效扫描；现有回归用独立对照 | 未公开，不作为产品补齐目标 |
| BXI-RUNTIME | BXI-PARALLEL / BXI-CUTOFF | 并行需 TBB 和线程安全输出；截止粒度当前固定上游默认10，是调优而非新算法 | 未公开 |

## 三维定向包围盒

完整公开合同参考：[固定版 Optimal_bounding_box](https://github.com/CGAL/cgal/tree/v6.2.1/Optimal_bounding_box)。[原生](../src/oriented_box.cpp)、[Python](../src/sindre_cgal/geometry_primitives.py)、[回归](../tests/test_oriented_box.py)。官方是近似优化，不是最小体积全局精确保证；映射/traits 与未文档化随机种子不另计。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| OBB-OUTPUT | OBB-CORNERS / OBB-TRANSFORM / OBB-MESH-OUT | 原生可输出八角点、对齐仿射变换、六面体；已有角点含旋转包含性、体积与退化回归 | 角点公开；仿射未公开，网格可用角点及已知拓扑组合 |
| OBB-INPUT | OBB-MESH-IN / OBB-HULL-PREPASS / OBB-ALL-POINTS | 图输入可通过顶点坐标适配；原生可关闭凸包预处理，本库固定开启，并处理规范化坐标 | 点输入适配等价，预处理公开固定；全点路径未公开 |


## 空间正交树

证据：[固定版 Orthtree](https://github.com/CGAL/cgal/tree/v6.2.1/Orthtree)、[原生](../src/point_orthtree.cpp)、[Python](../src/sindre_cgal/point_orthtree.py)、[回归](../tests/test_point_orthtree.py)。仅核对算法和用户几何查询，节点属性和通用 traits 后续核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| OCT-DOMAIN | OCT-POINT-2 / OCT-POINT-3 / OCT-POINT-HIGH / OCT-EMPTY-TRAITS / OCT-FACE-GRAPH | 原生四叉/八叉点树已绑定；更高维、空 traits 与面图树是独立合同 | 前两者公开 |
| OCT-REFINE | OCT-REFINE-DEPTH / OCT-REFINE-CAPACITY / OCT-REFINE-BOTH / OCT-REFINE-CUSTOM | 深度、容量、组合及自定义细分；本库组合受退化停止保护，单条件可用宽另一条件近似，自定义回调未公开 | 组合公开 |
| OCT-MUTATE | OCT-SPLIT / OCT-GRADE | 单节点细分及分级平衡，当前只返回成品拓扑 | 未公开 |
| OCT-WALK | OCT-PREORDER / OCT-POSTORDER / OCT-LEAVES / OCT-LEVEL | 四种原生遍历，可由序列化节点和子数组组合，而非已原生绑定 | 公共原生方法未公开 |
| OCT-QUERY | OCT-LOCATE / OCT-ADJACENCY / OCT-KNN / OCT-RADIUS / OCT-KNN-RADIUS / OCT-INTERSECT-GENERIC / OCT-INTERSECT-BALL | 任意查询点定位、相邻节点、近邻与半径约束、通用及球相交；现入口仅提供建树点对应叶子。测试含空树、重复点、分界、极端数值 | 未公开 |

## 包围体

证据：[固定版 Bounding_volumes](https://github.com/CGAL/cgal/tree/v6.2.1/Bounding_volumes/doc/Bounding_volumes)、[原生](../src/geometry_primitives.cpp)、[Python](../src/sindre_cgal/geometry_primitives.py)、[回归](../tests/test_geometry_primitives.py)。与定向包围盒和 Kernel 圆／球侧谓词分开。增量类、支撑点与求解合同后续细核。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| BV-PLANAR | BV-CIRCLE-2 / BV-ELLIPSE-2 / BV-RECTANGLE-2 / BV-PARALLELOGRAM-2 / BV-STRIP-2 | 最小圆、最小椭圆、最小矩形／平行四边形／条带；参考函数的条带是2D。现有圆谓词采用精确输入，输出有限浮点；矩形包含凸包预处理 | 圆和矩形公开 |
| BV-PCENTER | BV-PCENTER-2 / BV-PCENTER-3 / BV-PCENTER-4 | 轴对齐方形中心数 2、3、4，对应不同原生路径 | 未公开 |
| BV-DIMENSIONAL | BV-ELLIPSOID-APPROX-D / BV-SPHERE-POINTS-D / BV-ANNULUS-D | 任意维误差受控椭球近似、任意维点列最小球、环带 | 未公开 |
| BV-SOS | BV-SOS-POINTS-3 / BV-SOS-SPHERES-FLOAT / BV-SOS-SPHERES-EXACT | 当前只实例化三维点列特化；中心加半径的球列浮点或代数精确输出是独立合同 | 仅点列特化公开 |

## 空间排序

证据：[CGAL 6.2.1 原生入口](https://github.com/CGAL/cgal/blob/v6.2.1/Spatial_sorting/include/CGAL/spatial_sort.h)、[原生](../src/spatial_sorting.cpp)、[回归](../tests/test_spatial_sorting.py)。二维、三维各有 Hilbert 与多尺度排序，均测试 median／middle 策略、输入不变和原行号排列；不等同官方同输入对照。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SSORT-CART | SSORT-01 / SSORT-02 / SSORT-03 / SSORT-04 | 二／三维 Hilbert 与二／三维多尺度排序 | 公开 |
| SSORT-HIGH | SSORT-05 / SSORT-06 | 任意维 Hilbert 与多尺度排序；现入口拒绝 Nx4 | 未公开 |
| SSORT-SPHERE | SSORT-07 / SSORT-08 | 球面 Hilbert 与球面多尺度排序；不等同三维笛卡尔排序 | 未公开 |
| SSORT-TUNING | SSORT-09 / SSORT-10 / SSORT-11 | Hilbert 阈值、多尺度阈值、采样比例；包裹入口不传入这些选项 | 未公开 |
| SSORT-PARALLEL | SSORT-12 | 原生并发标签，适用策略和 TBB 前提待细核 | 候选 |
| SSORT-TRAITS | SSORT-13 | 通用排序、traits、属性映射扩展，不另算算法绑定 | 内部扩展 |

## 曲面网格拓扑

证据：[CGAL 6.2.1 曲面曲线](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_topology/doc/Surface_mesh_topology/CGAL/Curves_on_surface_topology.h)、[原生](../src/surface_cycle_topology.cpp)、[回归](../tests/test_surface_cycle_topology.py)。现接口限连通闭合流形三角网格；上游还支持二维组合图。已有球面和环面断言，本轮未新跑轮包。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SMT-CONTRACT | SMT-01 | 闭合边路径可收缩查询 | 公开 |
| SMT-WIDTH | SMT-02 / SMT-03 | 全局／指定起点最短不可收缩环，以边数为度量 | 公开 |
| SMT-WEIGHTED | SMT-04 / SMT-05 | 全局／有基点的加权不可收缩环，含欧氏或自定义权重 | 未公开 |
| SMT-FACE | SMT-06 | 交替经过面和顶点的面宽，不等同边宽 | 未公开 |
| SMT-HOMOTOPY | SMT-07 / SMT-08 / SMT-09 | 闭路径自由同伦、固定端点开路径同伦、是否同伦于简单环 | 未公开 |
| SMT-PATH | SMT-10 | 原生可编辑曲面路径，当前仅在包装内部构造 | 未公开 |

## 区间跳表

证据：[CGAL 6.2.1 原生接口](https://github.com/CGAL/cgal/blob/v6.2.1/Interval_skip_list/doc/Interval_skip_list/CGAL/Interval_skip_list.h)、[包装](../src/sindre_cgal/interval_index.py)、[回归](../tests/test_interval_index.py)。已有边界、重复、随机查询和动态更新测试；未新跑同输入 C++ 对照。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| ISL-UPDATE | ISL-01 / ISL-02 / ISL-03 | 空集／批量构建、插入、删除。批量插入为原生单元素循环；删除按稳定 ID 而非直接传区间值 | 公开 |
| ISL-QUERY | ISL-04 / ISL-05 | 枚举包含查询点的全部区间已绑定；独立布尔查询未绑定，不能把枚举当作同复杂度实现 | 仅枚举公开 |
| ISL-ADMIN | ISL-06 / ISL-07 / ISL-08 | 清空、全表迭代、流输出；流输出不属于算法范围 | 未公开 |

## 主成分几何拟合

证据：[CGAL 6.2.1 拟合与重心接口](https://github.com/CGAL/cgal/tree/v6.2.1/Principal_component_analysis/doc/Principal_component_analysis/CGAL)、[原生](../src/geometry_primitives.cpp)、[回归](../tests/test_geometry_primitives.py)。点拟合返回中心、单位方向／法向及拟合质量；方向符号无保证，本轮未新跑轮包。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| PCA-FIT-2 | PCA-FIT-2-POINT / PCA-FIT-2-MEASURE | 二维点集直线拟合、按线段／三角形／矩形／圆的测度拟合 | 未公开 |
| PCA-FIT-3 | PCA-FIT-3-LINE-POINT / PCA-FIT-3-PLANE-POINT / PCA-FIT-3-LINE-MEASURE / PCA-FIT-3-PLANE-MEASURE | 三维点集直线／平面拟合绑定 Dimension_tag<0>；线段、三角形、体积与球的测度模式不等同采样拟合 | 仅点集公开 |
| PCA-CENTROID | PCA-CENTROID-2 / PCA-CENTROID-3 | 独立范围质心和测度标签，不等同拟合时返回中心 | 未公开 |
| PCA-BARYCENTER | PCA-BARYCENTER-2 / PCA-BARYCENTER-3 | 具有非零总权重的点列质心，不等同广义重心坐标或定长几何对象运算 | 未公开 |

## 局部 Jet 曲面拟合

证据：[CGAL 6.2.1](https://github.com/CGAL/cgal/blob/v6.2.1/Jet_fitting_3/doc/Jet_fitting_3/CGAL/Monge_via_jet_fitting.h)、[原生](../src/surface_jet.cpp)、[回归](../tests/test_surface_jet.py)。现有测试包括抛物面带符号曲率、平面四阶和无效输入；本轮未重跑轮包。点集平滑／估计法向不在此重复计数。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| JET-MONGE | JET-MONGE-01 / JET-MONGE-02 / JET-MONGE-03 / JET-MONGE-04 | 一至四阶 Monge 输出；现有二至四阶，独立非零三阶对照待补 | 二至四阶公开 |
| JET-FIT | JET-FIT-DEGREE-HIGH / JET-MONGE-ORIENT | 上游拟合次数可高于输出次数；现限制为2至4。支持以给定法向调整输出方向 | 仅方向调整公开 |
| JET-DIAG | JET-DIAG-COND / JET-DIAG-PCA | 原生条件数已公开；局部 PCA 特征对不同于 Monge 方向，未返回 | 仅条件数公开 |
| JET-EXT | JET-GENERIC | 自定义核、SVD 和输出流为 C++ 扩展，不计独立几何算法 | 内部扩展 |

## 几何形状规则化

证据：[CGAL 6.2.1](https://github.com/CGAL/cgal/tree/v6.2.1/Shape_regularization)、[平面](../src/regularize_planes.cpp)、[轮廓](../src/regularize_contours.cpp)、[平面测试](../tests/test_regularize_planes.py)、[轮廓测试](../tests/test_regularize_contours_2.py)。轮廓规则化不等同任意线段集合规则化。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SR-PLANE | SR-PLANE-PARALLEL / SR-PLANE-ORTHOGONAL / SR-PLANE-COPLANAR / SR-PLANE-AXIS | 平行、正交、共面及绕轴规则化，独立开关与阈值，支持标识输入及自定轴 | 公开 |
| SR-CONTOUR | SR-CONTOUR-OPEN / SR-CONTOUR-CLOSED / SR-DIRECTION-LONGEST / SR-DIRECTION-MULTIPLE / SR-DIRECTION-CUSTOM | 开闭轮廓、最长边或多主向策略；未暴露用户自定义方向策略 | 除自定义方向外公开 |
| SR-SEGMENT | SR-SEGMENT-ANGLE / SR-SEGMENT-OFFSET / SR-SEGMENT-GROUPED | 任意线段角度／偏移及配置分组和邻域策略 | 未公开 |
| SR-GROUP | SR-GROUP-PARALLEL / SR-GROUP-ORTHOGONAL / SR-GROUP-COLLINEAR / SR-SEGMENT-UNIQUE | 平行／正交／共线分组与共线代表段提取，不等同轮廓操作 | 未公开 |
| SR-SOLVER | SR-QP-CUSTOM | 二次规划模型／求解器自定义是扩展接口，不算独立几何算法 | 未公开 |

## 平面内接极值

证据：[CGAL 6.2.1](https://github.com/CGAL/cgal/tree/v6.2.1/Inscribed_areas/doc/Inscribed_areas/CGAL)、[原生](../src/inscribed_areas.cpp)、[回归](../tests/test_planar_optimization_and_spanners.py)。静态求值有穷举对照；未新跑双平台轮包。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| INA-KGON | INA-KGON-AREA / INA-KGON-PERIMETER / INA-KGON-CUSTOM | 最大面积与周长 k 边形均公开；入口先建凸包并保留原点索引。自定义目标 traits 未公开 | 前两者公开 |
| INA-RECT | INA-RECT-QUERY / INA-RECT-SUPPORT | 静态最大轴对齐空矩形支持显式边界；四个接触支撑点不等同矩形角点，目前不返回 | 仅静态查询公开 |
| INA-STATE | INA-RECT-INSERT / INA-RECT-REMOVE / INA-RECT-CLEAR / INA-RECT-ITERATE | 插入仅用于内部建表，没有持久动态增删、清空或点迭代 API | 未公开 |

## 任意维凸多面体距离

证据：[CGAL 6.2.1](https://github.com/CGAL/cgal/blob/v6.2.1/Polytope_distance_d/doc/Polytope_distance_d/CGAL/Polytope_distance_d.h)、[原生](../src/convex_distance.cpp)、[回归](../tests/test_convex_distance.py)。原生精确齐次求解，覆盖 1 至 4 维算例、低秩、重叠及非法输入；本轮未新跑轮包。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| PD-DISTANCE | PD-SOLVE-D / PD-SQUARED-FLOAT / PD-WITNESS-FLOAT / PD-SUPPORT-IDS | 任意正维一次性求两凸包距离，返回浮点平方距离、两侧见证及原始支撑点索引 | 公开 |
| PD-EDGE | PD-DEGENERATE / PD-ZERO | 上游可查询空态退化；Python 拒绝空输入。零距离通过返回值表达，不另算一个算法 | 退化查询未公开；零结果可用 |
| PD-EXACT | PD-SQUARED-EXACT / PD-WITNESS-EXACT | 上游提供精确分子分母与齐次见证坐标，内部使用但不精确返回 | 未公开 |
| PD-STATE | PD-STATE-SET / PD-STATE-INSERT / PD-STATE-DIAG | 持久集合重设、单点或范围增量插入、环境维数／计数／校验等状态接口 | 未公开 |

## 读表注意

独立 PR 的源代码／原生轮包、官方同输入对照和提交规范检查为三类证据。通过原生回归不等于可以合并；例如 #14、#15、#17、#19 的相关原提交还需补变更日志。组合 #14/#15 尚无 Windows 同提交轮包证据。

共享原生模块的 #34（定向侧）与 #41（默认二维凸包）直接三方合并会在新增函数与更改签名的邻行产生文本冲突；在独立 Linux 测试副本保留两边函数／导出后，确实构建并运行 33/33（21 旧＋5＋7）。未修改两草稿，不等同正式合并或双平台验收。

每条分组内的多个模式 ID 需拆开做发行前证据追踪，不因共享测试文件而合并验收。状态仍为候选的项先做全库等价检查；优先扩已有入口，再评估选项及依赖。曲面形变见[独立证据](cgal-algorithm-completeness-deformation.md)。

## 已合入的组合验收

- [#44](https://github.com/SindreYang/sindre_cgal/pull/44)：落主线 `65ebaba`，包含 #9、#10、#23、#26、#29、#40、#42、#43。CPython 3.12 的 [Linux 安装轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49237379179/job/151475515672)与 [Windows 安装轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49237379179/job/151475515744)各 2,098 项通过。
- [#45](https://github.com/SindreYang/sindre_cgal/pull/45)：落主线 `045976e3`，包含 #32、#33、#34、#35、#36、#37、#38、#39、#41。CPython 3.12 的 [Linux 安装轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49238747467/job/151479987930)与 [Windows 安装轮包](https://github.com/SindreYang/sindre_cgal/actions/runs/49238747467/job/151479987919)各 2,171 项通过。

两次合入的 Git 树均与组合测试树相同。以上测试是轮包回归，不代表覆盖上游所有算法，也不改变审计模式计数。

- [#46](https://github.com/SindreYang/sindre_cgal/pull/46)：落主线 `dc9fbd9`，包含 #12、#16、#18、#20、#25、#28。Windows／Linux CPython 3.12 [安装包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49247904611)各 2,253 项，[官方同输入对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49247905209)各 81 项，合入树与验收树相同。

- [#47](https://github.com/SindreYang/sindre_cgal/pull/47)：落主线 `3176953`，包含 #22/#27。Windows／Linux CPython 3.12 [安装包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49258861635)各 2,284 项，[官方同输入对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49258861749)各 81 项，合入树与已测树相同。

## 二维 Alpha 包裹

依据 [CGAL 6.2.1 公开重载](https://github.com/CGAL/cgal/blob/v6.2.1/Alpha_wrap_2/include/CGAL/alpha_wrap_2.h)、[本仓原生调用](../src/alpha_wrap_2.cpp)、[Python 包装](../src/sindre_cgal/alpha_wrapping.py) 和[既有测试](../tests/test_alpha_wrap_2.py)。八种原生输入重载仅三种直接公开；本轮只核对源码，未新增同输入对照或安装包验收。

| 分组 | 模式 ID | 固定版公开模式 | 绑定与证据 |
| --- | --- | --- | --- |
| AW2 | AW2-01 | 点集 `(N,2)` | 直接原生绑定 |
| AW2 | AW2-02 | 线段汤 `(N,2,2)` | 直接原生绑定 |
| AW2 | AW2-03 | 三角形汤 `(N,3,2)` | 直接原生绑定；上游使用线段汤 oracle，非实体填充接口 |
| AW2 | AW2-04 | 点与索引面的多边形汤 | 未公开索引重载；手工展开环边不等于相同输入合同 |
| AW2 | AW2-05 | `Polygon_2` 单外环 | 未公开重载；可将闭环展开为线段 |
| AW2 | AW2-06 | `Polygon_with_holes_2` 外环与孔 | 未公开重载；逐环展开不代表默认保孔 |
| AW2 | AW2-07 | `MultipolygonWithHoles` 多区域输入 | 未公开；支持多区域输出并不等于支持此输入 |
| AW2 | AW2-08 | `MultiLineString` 开/闭折线集合 | 未公开重载；可展开相邻线段，不自动闭合开线 |
| AW2 | AW2-09 | 显式 `alpha` / `offset` | 直接公开，均为正长度 |
| AW2 | AW2-10 | 省略 `offset` | 上游默认 `alpha/30`；Python 要求显式传值，不计为新算法 |
| AW2 | AW2-11 | `cavity_points` 空腔种子 | `seed_points` 原生传入；包装层会拒绝无法保孔的结果 |
| AW2 | AW2-12 | `geom_traits` 自定义 | C++ 类型扩展；绑定固定 kernel，不另做数组接口 |
| AW2 | AW2-13 | 带孔多边形集合输出 | 公开为 `[[外环, 孔, ...], ...]`，外环逆时针、孔顺时针，不重复首点 |

## 三维重心坐标

对照 [CGAL 6.2.1 文档与公开头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Barycentric_coordinates_3)、[本库 C++](../src/barycentric_coordinates_3.cpp)和 [Python 包装](../src/sindre_cgal/barycentric_coordinates_3.py)。本轮只核对源码，不新增对照或轮包验收。

| 分组 | 模式 ID | 固定版公开模式 | 绑定与证据 |
| --- | --- | --- | --- |
| BC3 | BC3-TETRA | 四面体重心 | 已有原生入口，域内、边界与带符号域外坐标；输出 float64 |
| BC3 | BC3-WACH-FAST | Wachspress 基础策略 | 已有原生入口，限凸三角面笼 |
| BC3 | BC3-DH-FAST | 离散调和基础策略 | 已有原生入口，限凸三角面笼 |
| BC3 | BC3-MV-FAST | 均值基础策略 | 已有原生入口，含非凸笼；延伸平面奇异输入受限 |
| BC3 | BC3-WACH-EDGE | Wachspress 边界策略 | 原生 FAST_WITH_EDGE_CASES 的近共面投影未公开 |
| BC3 | BC3-DH-EDGE | 离散调和边界策略 | 同上；包装层精确命中面分类不等于近共面策略 |
| BC3 | BC3-MV-EDGE | 均值边界策略 | 同上；固定版无独立三维 PRECISE 策略 |
| BC3 | BC3-BOUNDARY | 独立边界查询 | 上游独立入口返回分类并写权重；包装内部边界路径不是同一 API |
| BC3 | BC3-EXTERIOR | 多面体笼域外求值 | 上游示例展示离散调和域外；Python 多面体笼域外返回 NaN，区别四面体 |
| BC3 | BC3-REUSABLE | 可复用笼求值器 | 绑定在单次批量调用内复用，不公开持久对象；独立自由函数不重复计入 |
| BC3 | BC3-TRAITS | 几何 traits／点属性映射 | C++ 类型扩展；数组入口固定 kernel，不作为独立算法 |

- [#48](https://github.com/SindreYang/sindre_cgal/pull/48)：落主线 `669aa82`，包含 #30/#31 分割标签及有效分数防挂起。Windows／Linux CPython 3.12 [安装包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49289858122)各 2,291 项，[CGAL 同输入对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49289858329)各 84 项（新增三项分割对照）；已核实合入树与已测树相同。#31 原头已经是主线祖先，GitHub 原 PR 仍指向功能分支，不代表修复尚未合入。

## 局部几何权重

[CGAL 6.2.1 官方文档及头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Weights)；[原生](../src/local_geometry_weights.cpp)／[包装](../src/sindre_cgal/geometry_weights.py)／[用例](../tests/test_geometry_weights.py)。本轮为源码核对，未运行新轮包或官方同输入对照。

| 分组 | 模式 ID | 固定版公开模式 | 绑定与范围 |
| --- | --- | --- | --- |
| WGT | WGT-COTANGENT / WGT-AUTHALIC / WGT-DISCRETE-HARMONIC / WGT-MEAN-VALUE / WGT-TANGENT / WGT-WACHSPRESS | 局部余切、保面积、离散调和、均值、正切、Wachspress | 二维／三维四点模板原生公开，拒绝退化邻面；返回未归一化局部标量，余切值不是已组装的拉普拉斯。 |
| WGT | WGT-TRIANGULAR / WGT-BARYCENTRIC-AREA / WGT-MIXED-VORONOI / WGT-UNIFORM-REGION | 三角形面积、重心区域、混合 Voronoi 区域、常量权重 | 已有二维／三维原生入口；首项是整片面积，中间两项是中间顶点贡献，常量为 1。 |
| WGT | WGT-VORONOI / WGT-INVERSE-DISTANCE / WGT-SHEPARD / WGT-THREE-POINT-FAMILY | 普通 Voronoi 区域、逆距离、Shepard 幂、二维三点参数族 | 未公开。普通与混合 Voronoi 分别计算；统一模板重载不另计。 |
| WGT | WGT-UNIFORM-LOCAL / WGT-HALF-COTANGENT / WGT-HALF-TANGENT | 局部常量、半余切、半正切 | 未直接公开；常量可直接构造，两个半权重是有文档的标量助手，不等于新网格算法。 |

## 二维锥图

[CGAL 6.2.1 官方文档及头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Cone_spanners_2)；[原生](../src/cone_graphs.cpp)／[包装](../src/sindre_cgal/spanners.py)／[用例](../tests/test_planar_optimization_and_spanners.py)。本轮为源码核对，未运行新轮包或官方同输入对照。

| 分组 | 模式 ID | 固定版公开模式 | 绑定与范围 |
| --- | --- | --- | --- |
| CSP2 | CSP2-THETA-ALL / CSP2-THETA-EVEN / CSP2-THETA-ODD / CSP2-YAO-ALL / CSP2-YAO-EVEN / CSP2-YAO-ODD | Theta／Yao 的全、偶、奇扇区 | 六种原生无向构图模式已公开。Theta 依据投影选边，Yao 按欧氏距离；二者返回的边长均为欧氏距离。 |
| CSP2 | CSP2-INITIAL-RAY | 初始扇区方向 | 已有可选首条边界，后续等角；不接受任意边界集合。 |
| CSP2 | CSP2-DIRECTED / CSP2-EXACT-FAN | 有向构图、代数精确扇区 | 未公开。有向选择不能从无向边集合还原；当前 EPICK 的精确谓词不等于代数精确构造。 |
| CSP2 | CSP2-BOUNDARIES-INEXACT / CSP2-BOUNDARIES-EXACT | 独立扇区边界计算：近似／精确 | 上游分别有计算策略，未公开为独立数组入口。 |
| CSP2 | CSP2-PLOT-EXPORT | gnuplot 输出辅助 | 显示用途，按范围排除；不当成待接算法。 |

- [#49](https://github.com/SindreYang/sindre_cgal/pull/49)：落主线 `c68baeb`，包含 #21/#24 点云 Poisson 采样与离群点移除。Windows／Linux CPython 3.12 [安装包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49303877861)各 2,333 项；已核实合入树与已测树相同。#24 原头已经是主线祖先，原 PR 仍指向功能分支。

## 随机几何与规则点生成

[CGAL 6.2.1 官方文档及头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Generator)；[原生](../src/simplex_sampling.cpp)及[用例](../tests/test_simplex_sampling.py)。本次只核对源码，不声明新生产轮包或 C++ 同输入验证。

| 分组 | 模式 ID | 固定版公开模式 | 绑定与范围 |
| --- | --- | --- | --- |
| GEN | GEN-TRI2 / GEN-TRI3 / GEN-TET3 | 二维三角形／三维三角形／四面体均匀取样 | 单单元参考形采样原生直接使用 CGAL，之后按重心坐标映射。 |
| GEN | GEN-TRI-RANGE2 / GEN-TRI-RANGE3 / GEN-MESH2-IN / GEN-MESH3-SURF / GEN-TET-MESH-IN | 三角形范围、二维网格域、三维表面及四面体网格体积 | 现有索引数组接口按面积或体积做加权分派，并返回原单元编号；不宣称原生迭代器或网格域谓词同合同。 |
| GEN | GEN-TET-MESH-BOUNDARY / GEN-TRI-SOUP3 / GEN-GRAPH-EDGE3 / GEN-SEGMENT2 / GEN-SEGMENT3 | 体网格边界、三角形汤、图边、二维／三维线段随机取样 | 未单独公开；可手工将部分输入转换给现有取样，不计同输入原生能力。 |
| GEN | GEN-DISC2 / GEN-CIRCLE2 / GEN-SQUARE2-IN / GEN-SQUARE2-BOUNDARY / GEN-CUBE3 / GEN-BALL3 / GEN-SPHERE3 / GEN-CUBED / GEN-BALLD / GEN-SPHERED | 二维、三维与任意维基本体／边界随机取样 | 未暴露；内部和表面分列，不能混用。 |
| GEN | GEN-SEGMENT2-REGULAR / GEN-GRID2 / GEN-GRID3 / GEN-GRIDD | 线段规则取样、二维／三维／任意维规则格 | 未公开对应几何模式；迭代与批量同模式，不重复。 |
| GEN | GEN-CONVEX-SET2 / GEN-SIMPLE-POLYGON2 / GEN-DISC-HULL2 / GEN-PERTURB2 / GEN-RANDOM-SELECTION / GEN-COLLINEAR2 | 凸点集、简单多边形、圆盘点集凸包、扰动、随机选择、共线点生成 | 均无专门公开；已有凸包算法不等于随机构造。 |
| GEN | GEN-COMBINATION / GEN-RNG-STATE | 组合枚举、随机状态 | 组合枚举属支撑工具；已有每次显式固定 seed，未暴露持久生成器状态。随机矩形头文件暂只留候选、不纳入稳定模式计数。 |

## 基础线性几何谓词与距离

[CGAL 6.2.1 官方文档及头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Kernel_23)；[原生](../src/geometry_primitives.cpp)／[包装](../src/sindre_cgal/geometry_primitives.py)／[用例](../tests/test_geometry_primitives.py)。本次只核对源码，不声明新生产轮包或 C++ 同输入验证。

| 分组 | 模式 ID | 固定版公开模式 | 绑定与范围 |
| --- | --- | --- | --- |
| K23 | K23-ORIENT-2 / K23-ORIENT-3 | 二维三点／三维四点定向 | 已有 EPECK 批量原生入口；精确符号针对传入的有限 float64 坐标。 |
| K23 | K23-BOUNDED-CIRCLE / K23-BOUNDED-SPHERE | 外接圆／球的有界侧 | 已有原生入口，符号与顶点绕向无关，退化定义单元被拒绝。 |
| K23 | K23-ORIENTED-CIRCLE / K23-ORIENTED-SPHERE | 外接圆／球的定向侧 | 上游独立原生谓词，批量入口未暴露。 |
| K23 | K23-LINEAR-INTERSECT-TEST / K23-LINEAR-INTERSECT-CONSTRUCT | 线性基本体相交判定／构造 | 未发现通用接口；不把网格布尔及圆／球专用接口当作替代；具体类型对仍待复核。 |
| K23 | K23-SQDIST-2 / K23-SQDIST-3 | 二维／三维基本体最小平方距离 | 未发现通用入口；网格和点集专门距离不等同，具体类型对仍待复核。 |

- [#51](https://github.com/SindreYang/sindre_cgal/pull/51)：落主线 `8a4e88c`，合入 #14/#15 的平面细化与共面裁剪。Windows／Linux CPython 3.12 [安装包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49318592098)各 2,345 项，[同输入对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49318592044)各 84 项。安装包覆盖新增联合面积回归；84 项不是单独的新增裁剪 C++ 对照。合入树等于已测树。

## 二维三角剖分拓扑数据结构

依据 [CGAL 6.2.1 官方文档和头文件](https://github.com/CGAL/cgal/tree/v6.2.1/TDS_2)。[现有三角剖分包装](../src/sindre_cgal/triangulation.py)／[用例](../tests/test_triangulation.py)。现有数组接口创建或计算三角剖分，不是可编辑的持久拓扑或 C++ 句柄。 本轮仅源码核对，未新增安装包或独立 C++ 对照证据。

| 分组 | 模式 ID | 上游公开模式 | 绑定与范围 |
| --- | --- | --- | --- |
| TDS2 | TDS2-DIM-COUNT / TDS2-RANGE / TDS2-MEMBERSHIP / TDS2-INCIDENCE / TDS2-MIRROR / TDS2-VALID | 维数与计数、实体范围、成员关系、邻接及度数、镜像索引、组合有效性 | 无直接 TDS 查询接口；其他网格邻接不自动算等价。 |
| TDS2 | TDS2-FLIP / TDS2-INSERT-LOCAL / TDS2-DIM-EDIT / TDS2-REMOVE-DEG3 / TDS2-HOLE | 翻边、面／边插入、低维状态变化、删除三度顶点、冲突空腔更新 | 无可编辑的 TDS 接口；原生包含一维等低维特殊状态。 |
| TDS2 | TDS2-ALLOCATE / TDS2-COPY / TDS2-SPLIT-JOIN / TDS2-DEG2 | 原始分配回收、带转换复制、拆分或收缩、二度顶点插入及逆操作 | 未直接暴露。低级分配不承诺维持有效拓扑；类型适配不是独立算法。 |

## 三维 Nef 集合

依据 [CGAL 6.2.1 官方文档和头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Nef_3)。[原生](../src/spatial_nef.cpp)／[包装](../src/sindre_cgal/spatial_nef.py)／[用例](../tests/test_spatial_nef.py)。 本轮仅源码核对，未新增安装包或独立 C++ 对照证据。

| 分组 | 模式 ID | 上游公开模式 | 绑定与范围 |
| --- | --- | --- | --- |
| N3 | N3-EMPTY / N3-COMPLETE / N3-HALFSPACE-OPEN / N3-HALFSPACE-CLOSED | 空集、全集、开／闭半空间 | 原生公开；扩展核包装将平面方向转换为公开 API 的正侧约定。 |
| N3 | N3-INTERSECT / N3-UNION / N3-DIFFERENCE / N3-SYM-DIFF / N3-COMPLEMENT / N3-INTERIOR / N3-CLOSURE / N3-BOUNDARY / N3-REGULARIZE | 交、并、差、对称差、补、内部、闭包、边界、正规化 | 均已有原生入口；普通布尔不隐式正规化。 |
| N3 | N3-LOCATION / N3-MEMBERSHIP | 定位与包含 | 原生定位到 SNC 单元；包装公开维度及标记，包含查询使用该标记，不是底层句柄接口。 |
| N3 | N3-FROM-MESH / N3-FROM-POLYGON / N3-FROM-POLYLINES / N3-FROM-POINTS / N3-FROM-SEGMENT | 网格、多边形、折线、点集、线段构造 | 固定版有原生构造，未直接公开。网格类型适配或单点重载不重复。 |
| N3 | N3-IS-SIMPLE / N3-IS-VALID / N3-IS-EMPTY / N3-IS-SPACE / N3-EQUALITY / N3-SUBSET / N3-PROPER-SUBSET | 简单性、有效性、空集／全集判定、相等与包含关系 | 未直接公开；构造与谓词不混，运算符别名或反向别名不新增。 |
| N3 | N3-CLIP-PLANE / N3-CLIP-OPEN / N3-CLIP-CLOSED | 单独平面裁剪及开／闭边界 | 固定版专门重载要求标准核及有界输入，当前扩展核包装未接；以半空间布尔组合不计为此重载。 |
| N3 | N3-AFFINE / N3-TO-MESH | 仿射变换、转换为多面体网格 | 未直接公开；原生多面体输出要求 simple Nef。句柄、访问器和内部球面图另待范围核对。 |

- [#50](https://github.com/SindreYang/sindre_cgal/pull/50)：落主线 `dffafb8`，包含原 #13 的有序边界点补洞。Windows／Linux CPython 3.12 [安装包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49331355700)各 2,357 项，原 #13 已合并，实际主线树与已测树相同。此次不单独声明上游同输入对照。
- [#53](https://github.com/SindreYang/sindre_cgal/pull/53)：落主线 `2d9f1df`，原 #17 已合并。Windows／Linux CPython 3.12 [安装包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49345075421)各 2,375 项，含原生 Hausdorff 距离阈值的方向、尺度与无效输入回归。合入树等于已测树；没有新增独立 CGAL C++ 同输入对照。
- [#52](https://github.com/SindreYang/sindre_cgal/pull/52)：落主线 `fca2d40`，原 #11 已合并。[Windows/Linux CPython 3.12 安装包回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49356988215)各 2,390 项、[既有同输入对照](https://github.com/SindreYang/sindre_cgal/actions/runs/49356988152)各 84 项，合入树等于已测树。84 项不是本次新增体积查询的独立对照。

## 三维三角剖分拓扑数据结构

[CGAL 6.2.1 文档和头文件](https://github.com/CGAL/cgal/tree/v6.2.1/TDS_3)。[现有包装](../src/sindre_cgal/triangulation.py)与[原生](../src/triangulation.cpp)是二维数组接口，非三维持久拓扑。 本轮仅源码核对。

| 分组 | 模式 ID | 公开模式 | 绑定与范围 |
| --- | --- | --- | --- |
| TDS3 | TDS3-DIM-COUNT / TDS3-RANGE / TDS3-MEMBERSHIP | 维数、计数、实体遍历、单纯形成员 | 未公开三维拓扑句柄或持续可编辑对象。 |
| TDS3 | TDS3-INCIDENCE-VERTEX / TDS3-INCIDENCE-EDGE / TDS3-MIRROR / TDS3-VALID | 顶点及边邻接／循环、镜像查询、组合有效性 | 上游区分顶点邻接与绕边环；当前二维数组结果不等价。 |
| TDS3 | TDS3-FLIP-FACET / TDS3-FLIP-EDGE / TDS3-INSERT-LOCAL / TDS3-HOLE | 翻面、翻边、局部插入、空腔星状插入 | 两个翻转是不同组合编辑；预检重载不重复。未暴露。 |
| TDS3 | TDS3-DIM-EDIT / TDS3-REMOVE-LOW-DEG / TDS3-ALLOCATE / TDS3-COPY | 升降维、按维度删除低度顶点、原始分配、复制 | 未公开；低级分配不保证拓扑有效，类型转换不另计。 |

## 三维几何三角剖分

[CGAL 6.2.1 文档和头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation_3)。对照[任意维原生](../src/delaunay_nd.cpp)、[二维原生](../src/triangulation.cpp)和[已有用例](../tests/test_delaunay_nd.py)；周期、受约束四面体化和体网格不算本包重载。 本轮仅源码核对。

| 分组 | 模式 ID | 公开模式 | 绑定与范围 |
| --- | --- | --- | --- |
| TRI3 | TRI3-BASE-LOCATE / TRI3-FAST-LOCATE / TRI3-SEGMENT-CELLS / TRI3-SEGMENT-SIMPLICES | 基础定位、快速定位策略、沿线段遍历胞元／混合单纯形 | 无持久三维几何结构入口。 |
| TRI3 | TRI3-BASE-INSERT / TRI3-BASE-INSERT-LOCATED / TRI3-BASE-INSERT-HULL / TRI3-BASE-FLIP-EDGE / TRI3-BASE-FLIP-FACET | 几何插入、已定位插入、凸／仿射包之外插入及两种几何翻转 | 未暴露；不计纯 TDS 编辑或检查重载。 |
| TRI3 | TRI3-DEL-BUILD / TRI3-DEL-UPDATE / TRI3-DEL-MOVE / TRI3-DEL-NEAREST / TRI3-DEL-CIRCUMSIDE / TRI3-DEL-CONFLICT | 三维 Delaunay 构建、增删、移动、最近点、外接球／圆侧与冲突区 | d-D 通用入口可输出三维单元，不等于专用三维 Delaunay 及其有状态查询。 |
| TRI3 | TRI3-DEL-DUAL-CELL / TRI3-DEL-DUAL-FACET / TRI3-DEL-PARALLEL | 对偶胞元中心、对偶面几何、并行编辑 | 未暴露；对偶面不是单独查询中心。 |
| TRI3 | TRI3-REG-BUILD / TRI3-REG-HIDDEN / TRI3-REG-UPDATE / TRI3-REG-NEAREST / TRI3-REG-POWERSIDE / TRI3-REG-CONFLICT | 非周期带权剖分、隐藏点、增删、幂最近点与侧判定、冲突区 | 未发现专用公开接口；不同于周期带权剖分。 |
| TRI3 | TRI3-REG-DUAL-CELL / TRI3-REG-DUAL-FACET / TRI3-REG-PARALLEL | 带权对偶胞元／面输出及并行编辑 | 未公开；重载及结构类型不重复计。 |

## 二维 Alpha 形状（Alpha_shapes_2）

证据：[官方类合同](https://github.com/CGAL/cgal/blob/v6.2.1/Alpha_shapes_2/doc/Alpha_shapes_2/CGAL/Alpha_shape_2.h)、[官方指南](https://github.com/CGAL/cgal/blob/v6.2.1/Alpha_shapes_2/doc/Alpha_shapes_2/Alpha_shapes_2.txt)、[Python](../src/sindre_cgal/alpha_shape.py)、[原生查询](../src/alpha_shape_2_common.h)、[Delaunay](../src/alpha_shape_2.cpp)、[带权 Regular](../src/weighted_alpha_shape_2.cpp)、[无权测试](../tests/test_alpha_shape_2.py)、[带权测试](../tests/test_weighted_alpha_shape_2.py)。仅源码核对；不等价于 Alpha Wrap，也不宣称新轮包或上游对照。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| AS2-BUILD | AS2-BUILD-DELAUNAY / AS2-BUILD-REGULAR | Nx2 有限唯一点构建二维 Delaunay 或带权 Regular，结果保留原输入行号 | 已绑定；原测含带权极限及隐藏行 |
| AS2-BUILD | AS2-BUILD-TRIANGULATION / AS2-REBUILD | 上游接受已有剖分或用 make_alpha_shape 替换整个族；本库内部构建不算独立公开入口。非增量插删 | 未公开 |
| AS2-MODE | AS2-MODE-GENERAL / AS2-MODE-REGULARIZED / AS2-SET-ALPHA | 同一剖分可重复给定非负 alpha 查询；GENERAL 保留奇异边和孤立可见点，正规化去除它们 | 已绑定；原测含 alpha=0 和切换模式 |
| AS2-OUTPUT | AS2-OUTPUT-COMPLEX / AS2-VISIBLE-HIDDEN | 面、普通/奇异无向边、孤立可见点；隐藏带权行可单独获取，不能与孤立点混淆 | 已绑定；隐藏行由可见索引补集确定 |
| AS2-SPECTRUM | AS2-SPECTRUM / AS2-SPECTRUM-SEARCH | 临界谱转 float64、修正带权移位后过滤负值；未直接公开 CGAL 精确 find/lower/upper 查找 | 谱已绑定；原生查找缺口 |
| AS2-CLASSIFY | AS2-CLASSIFY-POINT / AS2-CLASSIFY-FACE / AS2-CLASSIFY-EDGE / AS2-CLASSIFY-VERTEX | 上游四类状态谓词独立使用；构造输出时内部分类不代表 Python 公开四类标签 | 未公开 |
| AS2-ANALYSIS | AS2-SOLID-COMPONENTS / AS2-OPTIMAL-ALPHA | 实体连通分量计数，以及满足正规化包含和分量目标的临界 alpha；非普通图连通或枚举结果的别名 | 未公开 |
| AS2-PERIODIC | AS2-PERIODIC | 上游指南支持周期剖分；本库普通欧氏坐标不具周期语义 | 未公开 |

## 三维 Alpha 形状（Alpha_shapes_3）

证据：[官方指南和类合同](https://github.com/CGAL/cgal/tree/v6.2.1/Alpha_shapes_3/doc/Alpha_shapes_3)、[无权原生](../src/alpha_shape_3.cpp)、[带权原生](../src/weighted_alpha_shape_3.cpp)、[查询](../src/alpha_shape_3_common.h)、[Python](../src/sindre_cgal/alpha_shape.py)、[无权测试](../tests/test_alpha_shape_3.py)、[带权测试](../tests/test_weighted_alpha_shape_3.py)。仅源码与已有测试核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| AS3-FAMILY | AS3-FAMILY-UNWEIGHTED / AS3-FAMILY-WEIGHTED | Delaunay 或 Regular 原生形状族；带权 alpha 是有符号功率阈值，隐藏输入行号保留 | 已绑定 |
| AS3-MODE | AS3-GENERAL / AS3-REGULARIZED | 一般模式可返回奇异面/边/点；正规化输出用 GENERAL 的分类过滤，不等于切换原生对象模式 | 已支持输出语义 |
| AS3-SPECTRUM | AS3-SPECTRUM / AS3-EXACT-ALPHA | 有序原生临界值迭代器转 float64；EPIK 默认模板不提供精确事件比较选项 | 谱已绑定；精确比较未公开 |
| AS3-CLASSIFY | AS3-ENTITY-CLASSIFY / AS3-POINT-CLASSIFY | 原生内部四类单纯形分类被用于输出内部四面体和边界，但用户不能任意查询完整分类；无独立点分类 | 未公开 |
| AS3-ANALYZE | AS3-COMPONENT-COUNT / AS3-OPTIMAL-ALPHA | 原生实体分量数及最优 alpha；多个分量测试不等于分量查询功能 | 未公开 |
| AS3-FIXED | AS3-FIXED-UNWEIGHTED / AS3-FIXED-WEIGHTED / AS3-FIXED-DYNAMIC | 上游 Fixed_alpha_shape_3 是只用谓词的固定 alpha 正规化及点位编辑；一次 get_shape 仍用族，不是独立 Fixed 类 | 未公开 |

## 球面 Delaunay 剖分（Triangulation_on_sphere_2）

证据：[官方指南及头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation_on_sphere_2)、[原生](../src/spherical_triangulation.cpp)、[Python](../src/sindre_cgal/point_geometry.py)、[测试](../tests/test_spherical_triangulation.py)。不把球面与平面 Voronoi 或三维 Delaunay 混同；序列化和显示不是新增算法目标。仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SPHT-BUILD | SPHT-PROJECT / SPHT-DIRECT | 已有径向投影构建，可设中心/半径并返回投影点与原面行号；上游直接球面 traits 是不同输入合同 | 投影已绑定；直接 traits 未公开 |
| SPHT-FACES | SPHT-SOLID / SPHT-GHOST | 实面、半球 ghost 面分别输出；原测试含偏移缩放八面体、半球帽和 Euler 检查 | 已绑定 |
| SPHT-TOPOLOGY | SPHT-TOPOLOGY / SPHT-LOCATE | 原生边类型、邻接与维数查询、定位分类及局部索引；当前低维输入拒绝，面数组组合不是有状态拓扑 | 未公开 |
| SPHT-EDIT | SPHT-INSERT / SPHT-REMOVE | 上游有状态插入及删除，原生批量插入可空间排序；包装内部插入不等于公开编辑 | 未公开 |
| SPHT-DUAL | SPHT-DUAL-CHORD / SPHT-DUAL-ARC | 上游 Voronoi 对偶含三维弦段与球面圆弧，两种几何不可互代 | 未公开 |
| SPHT-QUERY | SPHT-PRIMAL-ARC / SPHT-VALID | 原生原边圆弧及独立 is_valid；面数组推得弦端点和内部校验都不算这两项公开能力 | 未公开 |

## 二维周期三角剖分（Periodic_2_triangulation_2）

证据：[官方指南与类合同](https://github.com/CGAL/cgal/tree/v6.2.1/Periodic_2_triangulation_2)、[原生入口](../src/periodic_delaunay_2.cpp)、[归一化与序列化](../src/periodic_delaunay.h)、[Python](../src/sindre_cgal/point_geometry.py)、[测试](../tests/test_periodic_delaunay.py)。仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| P2T-BUILD | P2T-BULK-DELAUNAY / P2T-DOMAIN-SQUARE | 原生批量插入；当前只支持平移的半开正方形，越界不自动环绕；测试含平移缩放及非法输入 | 已绑定 |
| P2T-OUTPUT | P2T-TRI-UNIQUE / P2T-OFFSET-OUTPUT | 原生 UNIQUE 三角形及角点偏移，保留输入行号；调用者解包坐标是组合 | 已绑定 |
| P2T-ITERATE | P2T-ITER-POINT / P2T-ITER-EDGE / P2T-ITER-STORED / P2T-ITER-UNIQUE-COVER / P2T-ITER-STORED-COVER | 上游点/边专用遍历及其他周期覆盖枚举方式；不按每种单纯形重复算覆盖模式 | 未公开 |
| P2T-COVER | P2T-COVER-QUERY / P2T-COVER-CONVERT | 1/9 重覆盖可表示性和显式转换；构建器内部转换不算公开 | 未公开 |
| P2T-EDIT | P2T-INSERT-LIVE / P2T-REMOVE / P2T-MOVE | 有状态增删移动；一次性批量构建不等价 | 未公开 |
| P2T-QUERY | P2T-LOCATE / P2T-NEAREST / P2T-CIRCUMCIRCLE | 周期定位、最近顶点和有向圆谓词 | 未公开 |
| P2T-CONFLICT | P2T-CONFLICTS / P2T-CONFLICT-BOUNDARY | Delaunay 冲突面及边界；联合入口不重计 | 未公开 |
| P2T-DUAL | P2T-DUAL-VERTEX / P2T-DUAL-EDGE | 周期 Voronoi 点及线段，并非欧氏对偶 | 未公开 |
| P2T-HIERARCHY | P2T-HIERARCHY | 上游分层动态加速和定位；非当前批量剖分 | 未公开 |

## 三维约束 Delaunay（Constrained_triangulation_3）

证据：[官方指南](https://github.com/CGAL/cgal/blob/v6.2.1/Constrained_triangulation_3/doc/Constrained_triangulation_3/Constrained_triangulation_3.txt)、[原生类](https://github.com/CGAL/cgal/blob/v6.2.1/Constrained_triangulation_3/include/CGAL/Conforming_constrained_Delaunay_triangulation_3.h)、[原生入口](../src/constrained_tetrahedralization.cpp)、[Python](../src/sindre_cgal/constrained_tetrahedralization.py)、[测试](../tests/test_constrained_tetrahedralization.py)。不是二维约束剖分或 Mesh_3 质量优化，Medit I/O 不计。仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| CT3-INPUT | CT3-MESH / CT3-POLYGON-SOUP / CT3-PATCH-IDS / CT3-GENERAL-PLC | 现入口仅接受单个外向闭合、无自交三角壳；不暴露独立 soup、调用者共面片约束标签及更广的 PLC 输入 | 闭壳已绑定；其余未公开 |
| CT3-CELLS | CT3-FINITE-CELLS / CT3-DOMAIN-LABEL | 返回正向有限四面体，含有限外部单元；壳体内外用包装层自无限单元越非约束邻接洪泛，不是上游域标签算法 | 单元原生；标签为包装 |
| CT3-PROVENANCE | CT3-FACET-PROVENANCE / CT3-STEINER-PROVENANCE | 原生约束面及源面索引；包装另把新点标为 -1，已有凹形、Steiner 来源用例 | 面原生；点映射为包装 |
| CT3-QUERY | CT3-HANDLE-QUERIES / CT3-KERNEL-CONTROL | 原生持久剖分、面约束成员/遍历/数量和校验，以及精确构造 traits 选择，不在现有数组接口公开 | 未公开 |

## 三维周期三角剖分（Periodic_3_triangulation_3）

证据：[官方指南/头文件](https://github.com/CGAL/cgal/tree/v6.2.1/Periodic_3_triangulation_3)、[Delaunay](../src/periodic_delaunay_3.cpp)、[Regular](../src/periodic_regular_3.cpp)、[Python Delaunay](../src/sindre_cgal/point_geometry.py)、[Python Regular](../src/sindre_cgal/periodic_regular.py)、[Delaunay 测试](../tests/test_periodic_delaunay.py)、[Regular 测试](../tests/test_periodic_regular_3.py)。周期 Mesh_3 属独立包。仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| P3T-BUILD | P3T-DELAUNAY / P3T-REGULAR / P3T-DOMAIN | 无权与带权均原生；现有周期域是半开立方体，带权入口限制 0≤w<周期边长²/64 | 已绑定 |
| P3T-OUTPUT | P3T-UNIQUE-TET / P3T-HIDDEN | 原生 UNIQUE 四面体及偏移；包装提供代表行和可见掩码，不等于持久隐藏点接口 | 四面体原生；隐藏行映射为包装 |
| P3T-ITERATE | P3T-ITER-STORED / P3T-ITER-STORED-DOMAIN / P3T-ITER-UNIQUE-DOMAIN / P3T-ITER-LOWER | 其他覆盖枚举与原生低维单纯形/邻接遍历；四面体切片仅可组合部分结果 | 未公开 |
| P3T-STATE | P3T-COVER / P3T-EDIT / P3T-LOCATE | 1/27 重覆盖控制、持久编辑和带偏移/分类的定位；内部覆盖处理不算公开 | 未公开 |
| P3T-QUERY | P3T-NEAREST / P3T-SIDE / P3T-VALID | 最近普通点/功率点、球/功率球谓词、原生有效性检查；当前仅内部检查有效性 | 未公开 |
| P3T-DUAL | P3T-DUAL-POINT / P3T-DUAL-LOWER | 原生周期外接/功率中心和低维对偶线段、面、多面体 | 未公开 |

## 任意维三角剖分（Triangulation）

证据：[官方指南与类合同](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation/doc/Triangulation)、[原生入口](../src/delaunay_nd.cpp)、[Python](../src/sindre_cgal/high_dimensional_geometry.py)、[测试](../tests/test_delaunay_nd.py)。仅源码核对。不重计普通 2D/3D 或远点剖分；远点算法内部用普通 Triangulation 建提升包络，不代表泛型普通剖分入口。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| TD-BUILD | TD-DELAUNAY-BUILD / TD-PLAIN-BUILD | 现用上游现代动态维数 Delaunay，一次性接收 4–8D 满秩数组；普通泛型 Triangulation 不直接公开 | Delaunay 已绑定；普通构建未公开 |
| TD-OUTPUT | TD-DELAUNAY-CELLS / TD-DELAUNAY-ADJ / TD-DELAUNAY-HULL / TD-DELAUNAY-REP | 输出定向有限单元、对顶点对齐邻接、定向边界、重复行代表；数组序列化不是额外原生算法 | 已支持；现有测试含邻接互反与空外接球 |
| TD-DIMENSION | TD-AFFINE-LOW-RANK / TD-RANGE-INFINITE | 上游支持当前维数小于环境维数及无限单元遍历；现入口拒低秩且邻接 -1 不等于遍历无限实体 | 未公开 |
| TD-LOCATE | TD-LOCATE / TD-LOCATE-CLASS | 包含单元查询与顶点/面/胞体或凸包和仿射包外分类；提示重载不重复算 | 未公开 |
| TD-MUTATE | TD-INSERT-LIVE / TD-INSERT-SIMPLEX / TD-INSERT-OUTSIDE / TD-INSERT-CAVITY / TD-DELAUNAY-REMOVE | 上游有状态插入、指定单纯形/凸包外/空腔插入及删除；内部构建不等价 | 未公开 |
| TD-REGULAR | TD-REGULAR-BUILD / TD-REGULAR-INSERT / TD-REGULAR-STAR | 任意维带权功率剖分、动态插入和有条件星域插入；2D/3D 带权入口不计 | 未公开 |
| TD-CHECK | TD-VALID | 独立原生结构有效性检查；普通满秩和空单元守卫不等价 | 未公开 |

## 双曲平面 Delaunay（Hyperbolic_triangulation_2）

证据：[官方类合同](https://github.com/CGAL/cgal/blob/v6.2.1/Hyperbolic_triangulation_2/doc/Hyperbolic_triangulation_2/CGAL/Hyperbolic_Delaunay_triangulation_2.h)、[原生](../src/hyperbolic_triangulation.cpp)、[Python](../src/sindre_cgal/hyperbolic_triangulation.py)、[测试](../tests/test_hyperbolic_triangulation.py)。不是周期 Bolza 剖分或双曲曲面群。仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| HYP2-BUILD | HYP2-BUILD / HYP2-TRAITS | 原生精确圆核，输入是 Poincaré 开单位圆盘内有限二维点，重复选首行；无单位圆边界理想点或替代代数 traits 选项 | 构建已绑定；其他 traits 未公开 |
| HYP2-OUTPUT | HYP2-FACES / HYP2-EDGES | 原生分类后返回面及测地边端点，边可没有关联面；端点索引不是实际几何弧 | 已绑定；原测含边界、退化及等距变换 |
| HYP2-GEOMETRY | HYP2-GEODESIC / HYP2-LOCATE / HYP2-EDIT | 上游双曲线段/三角形构造、分类定位和动态增删；数组批量剖分不等价 | 未公开 |
| HYP2-DUAL | HYP2-VORONOI-VERTEX / HYP2-VORONOI-EDGE | 双曲 Voronoi 面中心及边几何，不等于欧氏对偶 | 未公开 |
| HYP2-CHECK | HYP2-VALID | 原生持久剖分有效性查询区别于输入校验 | 未公开 |

## 二维 Voronoi 适配器（Voronoi_diagram_2）

证据：[官方指南](https://github.com/CGAL/cgal/blob/v6.2.1/Voronoi_diagram_2/doc/Voronoi_diagram_2/Voronoi_diagram_2.txt)、[官方头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Voronoi_diagram_2/include/CGAL/Voronoi_diagram_2.h)、[原生](../src/voronoi_2.cpp)、[Python](../src/sindre_cgal/voronoi_2.py)、[测试](../tests/test_voronoi_2.py)。仅源码核对；不以对偶图邻接代替 Voronoi 适配接口。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| VDA-SITES | VDA-POINT / VDA-REGULAR / VDA-APOLLONIUS / VDA-SEGMENT | 上游点站点、功率站点、加性带权及混合点线段适配；当前直接构造原生欧氏点 VoronoiDiagram2 | 点站点已绑定；其余未公开 |
| VDA-POLICY | VDA-POLICY-CACHED / VDA-POLICY-UNCACHED / VDA-POLICY-IDENTITY | 当前固定原生缓存去退化策略，去除共圆零长边；无非缓存或保留退化选项 | 仅缓存策略已绑定 |
| VDA-GEOMETRY | VDA-BOUNDED / VDA-UNBOUNDED / VDA-INCIDENCE | 返回带原站点索引的有限点/线段、射线、共线全直线及入射站点；不是完整半边结构 | 已绑定；原测含共圆、共线和有界单元 |
| VDA-NAV | VDA-HALFEDGE / VDA-LOCATE | 原生点站点定位返回2/1/0维和等距站点，空输入 -1 为包装；未公开半边/面环游 | 定位已绑定；半边未公开 |
| VDA-EDIT | VDA-MUTATION / VDA-ADAPT-EXISTING | 支持适当 traits/policy 时的动态编辑与现有对偶剖分适配；重复只读查询不等价 | 未公开 |

## 欧氏线段 Delaunay 图（Segment_Delaunay_graph_2）

证据：[官方指南与类合同](https://github.com/CGAL/cgal/tree/v6.2.1/Segment_Delaunay_graph_2)、[原生](../src/segment_delaunay.cpp)、[站点适配](../src/planar_segment_sites.h)、[Python](../src/sindre_cgal/segment_delaunay.py)、[测试](../tests/test_segment_delaunay.py)。不重计 L∞ 与 Voronoi 适配；仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SDG2-BUILD | SDG2-BUILD-POINT / SDG2-BUILD-SEGMENT / SDG2-BUILD-MIXED | 普通欧氏图由原生逐站插入；数组支持纯点、纯线段或混合，不等于上游专项范围排序入口 | 已绑定 |
| SDG2-OUTPUT | SDG2-OUTPUT-SITES / SDG2-SOURCE-MAP / SDG2-FINITE-EDGES | 有限站点及边按站点行输出；稳定顺序、重复及共享端点 CSR 是包装序列化，不是原生遍历接口 | 已绑定；映射是包装 |
| SDG2-QUERY | SDG2-NEAREST | 原生最近站点批量查询，空图 -1，内部起点提示不公开；不保证所有并列站点 | 已绑定 |
| SDG2-INTERSECT | SDG2-INTERSECTION-SPLIT | 上游可自动拆内交与重叠；现入口只允许共享端点和完整重复，内部相交需预拆 | 未公开 |
| SDG2-UPDATE | SDG2-INSERT-LIVE / SDG2-RANGE-SORTED / SDG2-HIERARCHY | 持久增量插入、原生排序/索引批量、加速层次；现构建器不暴露 | 未公开 |
| SDG2-TOPOLOGY | SDG2-INCIDENCE / SDG2-INFINITE / SDG2-VALID | 原生环游、有限/无限对象及独立校验；有限边数组/输入守卫不等价 | 未公开 |

## 切比雪夫线段 Delaunay（Segment_Delaunay_graph_Linf_2）

证据：[官方指南](https://github.com/CGAL/cgal/blob/v6.2.1/Segment_Delaunay_graph_Linf_2/doc/Segment_Delaunay_graph_Linf_2/Segment_Delaunay_graph_Linf_2.txt)、[原生](../src/segment_delaunay_linf.cpp)、[Python](../src/sindre_cgal/segment_delaunay.py)、[测试](../tests/test_segment_delaunay_linf.py)。本节只计 L∞ 特有模式，不重复共用的来源、邻接和查询输出。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| LINF-GRAPH | LINF-METRIC | metric='linf' 直接构造原生切比雪夫图，并非给欧氏图重排序；原有测试含混合站点与有理数距离比较 | 已绑定 |
| LINF-TRAITS | LINF-INTERSECTING / LINF-FILTER | 上游有相交站点和不同过滤策略；本库固定过滤且不许内部相交，共端点可用 | 固定过滤；其他模式未公开 |
| LINF-HIERARCHY | LINF-HIERARCHY | 上游专用多级结构加速定位，现为平面图一次构建 | 未公开 |
| LINF-DUAL | LINF-VORONOI | 原生 L∞ 图/层次的 Voronoi 适配与对偶几何，站点邻接不是对偶输出 | 未公开 |

## 加性权重 Apollonius 图（Apollonius_graph_2）

证据：[官方指南与原生头](https://github.com/CGAL/cgal/tree/v6.2.1/Apollonius_graph_2)、[原生](../src/apollonius_graph.cpp)、[Python](../src/sindre_cgal/apollonius.py)、[测试](../tests/test_apollonius.py)。加性权重不是平方功率距离；本节不重计通用 Voronoi 半边适配。仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| APO-GRAPH | APO-BUILD / APO-NEAREST | 原生有符号加性权重构建，最近站点仅返回一个代表，重复选首行，空 -1；已有随机加性距离对照 | 已绑定 |
| APO-VISIBILITY | APO-VISIBLE / APO-HIDDEN / APO-HIDDEN-PARENT / APO-HIDDEN-POLICY | 可见原始行；隐藏行是可见补集（含重复），非原生隐藏迭代器。隐藏归属关系/保留策略不可选 | 可见原生；隐藏为包装；归属/策略未公开 |
| APO-TOPOLOGY | APO-EDGES / APO-TOPOLOGY | 返回原行映射的有限邻接（退化时可含剖分边），不是测量对偶边或原生面环游 | 邻接已绑定；环游未公开 |
| APO-MUTABLE | APO-EDIT / APO-HIERARCHY | 在线增删可触发隐藏站点恢复；层级加速独立于普通最近提示 | 未公开 |
| APO-DUAL | APO-DUAL-FACE / APO-DUAL-BISECTOR | 原生加权对偶面构造与边/射线几何，不是当前位置索引或半边适配 | 未公开 |

## 三维凸分解（Convex_decomposition_3）

证据：[固定版官方指南](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_decomposition_3/doc/Convex_decomposition_3/Convex_decomposition_3.txt)、[原生](../src/convex_decomposition_3.cpp)、[检查](../src/convex_decomposition_checks.cpp)、[Python](../src/sindre_cgal/convex_decomposition.py)、[测试](../tests/test_convex_decomposition_3.py)。仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| CD3-EXACT | CD3-EXACT-NEF / CD3-EXACT-SHELL | 原生有界精确 Nef 凸分解；现入口从单个外向、闭合、不自交三角壳私下构造 Nef，不暴露带选择标记的原对象就地处理 | 壳入口已绑定，原 Nef 对象模式未公开 |
| CD3-EXTRACT | CD3-EXACT-EXTRACT / CD3-EXACT-SHELL-NEF | 原生选中体壳遍历转数组，附凸性和体积检查；直接返回保留标记的 Nef 壳对象不公开 | 数组输出已支持 |
| CD3-APPROX | CD3-ACD-COVER / CD3-ACD-VOXEL-CLOSED / CD3-ACD-VOXEL-OPEN | H-VACD 是可以含外部多余体积的近似覆盖，不是精确分区；闭壳填充与非闭壳射线分类为不同输入能力 | 未公开 |
| CD3-APPROX | CD3-ACD-MAX-PARTS / CD3-ACD-MAX-DEPTH / CD3-ACD-REFIT / CD3-ACD-VOXELS / CD3-ACD-ERROR / CD3-ACD-SPLIT-CONCAVITY / CD3-ACD-SPLIT-MID | 有上限的合并结果、层级深度、边界重拟合、体素预算、体积差与凹点/中点分割；均为同一近似算法的设置 | 未公开 |

## 二维平移脱模判定（Set_movable_separability_2）

证据：[CGAL 6.2.1 指南与算法](https://github.com/CGAL/cgal/tree/v6.2.1/Set_movable_separability_2)。简单闭合多边形，相邻三点不共线；建议精确谓词及构造。允许接触边界滑出。现主线无对应该包的独立原生接口或专项测试；普通变换不是脱模判定。仅源码审计。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SMS2-OPENING | SMS2-TOP-EDGES / SMS2-EDGE-DIRECTIONS | 枚举开口边及各自闭合的可拔出方向区间；也可只查询指定开口边 | 未公开 |
| SMS2-DIRECTION | SMS2-DIRECTION-ANY / SMS2-DIRECTION-EDGE | 判断给定方向能否经任意开口脱模，或只针对指定边判断；不含旋转或一般运动规划 | 未公开 |

## 球面 Nef 集合（Nef_S2）

证据：[固定版上游](https://github.com/CGAL/cgal/tree/v6.2.1/Nef_S2)、[原生](../src/convex_spherical_intersection.cpp)、[Python](../src/sindre_cgal/convex_spherical_intersection.py)、[现有精确分数射影用例](../tests/test_convex_spherical_intersection.py)。不重复球面剖分或 Nef_3；本次仅核对源码。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| NS2-CONSTRUCT | NS2-CLOSED-CONVEX / NS2-HEMISPHERE-CLOSED / NS2-HEMISPHERE-OPEN / NS2-ARRANGEMENT / NS2-EMPTY-FULL | 本库为求交内部构造 z>0 半球内闭凸最短大圆弧环，并非持久 Nef；上游可构造开闭半球、一般排列、空集或全集 | 闭凸输入存在，其余未公开 |
| NS2-INTERSECT | NS2-INTERSECTION / NS2-LOWER-DIM | 精确全维求交输出归一整数方向及近似单位向量；完全分离为空，边/点接触明确拒绝，不能当作空集 | 全维已绑定；低维未公开 |
| NS2-BOOLEAN | NS2-UNION / NS2-DIFFERENCE / NS2-XOR / NS2-COMPLEMENT | 其他原生集合布尔运算没有继承求交入口 | 未公开 |
| NS2-TOPOLOGY | NS2-INTERIOR / NS2-BOUNDARY / NS2-CLOSURE / NS2-REGULARIZATION | 原生拓扑操作与独立 Nef 结果；有序输出环不等于边界集合 | 未公开 |
| NS2-QUERY | NS2-RELATION / NS2-LOCATE / NS2-SPHEREMAP | 原生相等/包含、标记对象定位及一般球面拓扑遍历 | 未公开 |

## 可编辑索引曲面网格（Surface_mesh）

[CGAL 6.2.1 头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh/include/CGAL/Surface_mesh/Surface_mesh.h)与[使用指南](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh/doc/Surface_mesh/Surface_mesh.txt)。仅源码核对。数组边界的静态拓扑输出不等价于可编辑的原生对象。容器存储选项、IO、展示及通用 PMP 不计入此节。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SMESH-BUILD | SMESH-BUILD | 按不透明索引逐点加点和逐面添加多边形；失败面返回无效面描述符 | 无持久构造 |
| SMESH-RANGE | SMESH-RANGE | 迭代在用的顶点、边、半边及面，不含逻辑删除的项 | 无持久查询 |
| SMESH-INCIDENCE | SMESH-INCIDENCE | 半边方向、关联顶点／面及绕点或绕面的有序环；[静态连接输出](../src/sindre_cgal/polygon_mesh_connectivity.py)不是持久句柄访问 | 静态输出部分相关 |
| SMESH-BORDER | SMESH-BORDER | 可查边、半边和顶点的边界状态；顶点查询可检查所有入射半边 | 无持久查询 |
| SMESH-POINT-EDIT | SMESH-POINT-EDIT | 基于现有顶点索引读取或修改坐标，不重建拓扑 | 未独立公开 |
| SMESH-REMOVE | SMESH-REMOVE | 逻辑删除描述符，不自行修复连接，不等同 PMP 修复 | 未独立公开 |
| SMESH-COMPACT | SMESH-COMPACT | 回收已删除元素并重排索引；已有索引可能失效 | 未独立公开 |
| SMESH-PROPERTY | SMESH-PROPERTY | 按实体种类关联带类型属性；可查询／移除属性图 | 未独立公开 |
| SMESH-JOIN | SMESH-JOIN | 拼接两个互不连接的网格并复制兼容属性，不焊接，不是相邻面的合并 | 未独立公开 |
| SMESH-VALID | SMESH-VALID | 检查描述符和连接的一致性，不检查几何自交或体域 | 无持久查询 |

## 半边与多面体共有 Euler 操作（HalfedgeDS、Polyhedron）

[固定版半边装饰器](https://github.com/CGAL/cgal/blob/v6.2.1/HalfedgeDS/doc/HalfedgeDS/CGAL/HalfedgeDS_decorator.h)、[固定版 Polyhedron_3](https://github.com/CGAL/cgal/blob/v6.2.1/Polyhedron/include/CGAL/Polyhedron_3.h)。两包共用的拓扑行为只登记一次；不计内部存储模板、迭代辅助、IO 或显示。绑定和测试源码已比对，未针对本次清点重跑。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| HDS-FACE-JOIN | HDS-FACE-JOIN | 沿一条指定共享半边合并相邻面；[HalfedgeDS 绑定](../src/halfedge_face_join.cpp)与[测试](../tests/test_halfedge_face_join.py)限输入为一对共面邻接多边形 | 限定模式已公开 |
| HDS-FACE-SPLIT | HDS-FACE-SPLIT | 两个非相邻既有顶点之间插入对角线；[Polyhedron 绑定](../src/polyhedral_facet_split.cpp)和[测试](../tests/test_polyhedral_facet_split.py)限选中的共面严格凸面，返回面来源 | 限定模式已公开 |
| HDS-VERTEX-SPLIT-JOIN | HDS-VERTEX-SPLIT-JOIN | 局部顶点扇拆分及逆向合并 | 未独立公开 |
| HDS-LOOP-SPLIT-JOIN | HDS-LOOP-SPLIT-JOIN | 指定三边闭环切缝／对合，不是按几何平面裁剪 | 未独立公开 |
| HDS-CENTER-EDIT | HDS-CENTER-EDIT | 面的中心顶点插入与逆操作，基于连接而非几何中心策略 | 未独立公开 |

### Polyhedron 补充行为

[固定版指南](https://github.com/CGAL/cgal/blob/v6.2.1/Polyhedron/doc/Polyhedron/Polyhedron.txt)。`Polyhedron_incremental_builder_3` 目前仅为[内部数组转换](../src/compas.h)，不计公开构造。全局方向反转与既有网格方向能力重叠，不额外计数。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| POLY3-SPLIT-EDGE | POLY3-SPLIT-EDGE | 选择一条现有边插入一个顶点，区别于按长度批量细分 | 未独立公开 |
| POLY3-BORDER-HOLE | POLY3-BORDER-HOLE | 把指定面变成边界开口或以单面填回拓扑环；不做三角化、细分或公平化 | 未独立公开 |
| POLY3-BORDER-GROW | POLY3-BORDER-GROW | 沿开口半边连接新面，可同时增加一个顶点，与闭合整个环的填面不同 | 未独立公开 |
| POLY3-ERASE-SCOPED | POLY3-ERASE-SCOPED | 删除指定面或从选择的半边删除相连分量，维护 Euler 连接；不是按几何阈值筛选 | 未独立公开 |

## 曲面骨架提取（Surface_mesh_skeletonization）

[CGAL 6.2.1 公共方法](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_skeletonization/include/CGAL/Mean_curvature_flow_skeletonization.h) · [原生](../src/skeletonization.cpp) · [Python](../src/sindre_cgal/skeletonization.py) · [测试](../tests/test_skeletonization.py)。折线是现有骨架图的遍历结果，不重复登记。 本轮仅核对源码与现有用例。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SMSK-EXTRACT | SMSK-EXTRACT / SMSK-GRAPH / SMSK-SOURCE-MAP | 均曲率流自动提取、无向骨架图与原顶点归属；本库对单个闭合三角流形检查输入，测试覆盖单节点和完整映射 | 已公开 |
| SMSK-STEP-GEOMETRY | SMSK-STEP-GEOMETRY / SMSK-STEP-FULL | 单次几何收缩／含重网格与退化处理的完整迭代 | 未公开 |
| SMSK-REMESH-COLLAPSE | SMSK-REMESH-COLLAPSE / SMSK-REMESH-SPLIT / SMSK-DEGENERACY | 收缩过程里的独立坍缩、拆面与退化检测；组合 remesh 不另计 | 未公开 |
| SMSK-MESO | SMSK-MESO / SMSK-CONVERT | 中间网格访问、显式转骨架图；不等同自动流程的最终输出 | 未公开 |
| SMSK-CONVERGENCE | SMSK-CONVERGENCE | 最大迭代数与面积变化停止阈值；自动流程已有默认收敛条件 | [#54](https://github.com/SindreYang/sindre_cgal/pull/54) 已合并至 `cca871c`，[Windows 与 manylinux CPython 3.12](https://github.com/SindreYang/sindre_cgal/actions/runs/49436670435) 安装回归各 2,412 项通过 |
| SMSK-MEDIAL | SMSK-MEDIAL / SMSK-REMESH-THRESHOLDS | 居中开关与权重、原生最小边长及最大角阈值；默认居中并非缺失 | 当前不可配置 |
| SMSK-PIN | SMSK-PIN | 对阶段性收缩固定顶点；上游说明可能阻碍收敛 | 未公开 |

## 曲面分区近似（Surface_mesh_approximation）

[CGAL 6.2.1 手册](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesh_approximation/doc/Surface_mesh_approximation/Surface_mesh_approximation.txt) · [原生](../src/surface_approximation.cpp) · [Python](../src/sindre_cgal/surface_approximation.py) · [测试](../tests/test_surface_approximation.py)。不把模板自定义度量当作 Python 缺口，也不与网格简化或 ACVD 重复。 本轮仅核对源码与现有用例。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| VSA-METRIC-L21 | VSA-METRIC-L21 / VSA-METRIC-L2 | 分别以法线偏差与到拟合平面的距离衡量代理误差 | L²,¹ 已公开；L² 已由 [#55](https://github.com/SindreYang/sindre_cgal/pull/55) 合并至 `603c9dc`；[Windows 与 manylinux CPython 3.12 安装回归](https://github.com/SindreYang/sindre_cgal/actions/runs/49427218898) 各 2,399 项通过，无新独立 C++ oracle |
| VSA-SEED-HIERARCHICAL | VSA-SEED-HIERARCHICAL / VSA-SEED-INCREMENTAL / VSA-SEED-RANDOM | 层次、增量、随机三种初始化；现测试明确拒绝随机 | 前两项已公开 |
| VSA-PROXY-BUDGET | VSA-PROXY-BUDGET / VSA-ERROR-DROP / VSA-LLOYD-ITERATIONS | 代理数上限、误差下降阈值和外层迭代 | 已公开 |
| VSA-PARTITION | VSA-PARTITION / VSA-PROXY-NORMALS | 原始面行对齐的分区及代理法线；法线不是完整平面参数 | 已公开 |
| VSA-MESH-EXTRACT | VSA-MESH-EXTRACT / VSA-ANCHOR-SUBDIVIDE / VSA-ANCHOR-OPTIMIZE / VSA-ANCHOR-DIHEDRAL | 提取网格、锚点细分比、位置优化和按二面角加权 | 前三项已公开 |
| VSA-EDIT-ADD | VSA-EDIT-ADD / VSA-EDIT-MERGE / VSA-EDIT-SPLIT / VSA-EDIT-TELEPORT | 原生有状态代理新增、合并、拆分与迁移；单次分区不是等价操作 | 未公开 |
| VSA-SEED-RELAXATION | VSA-SEED-RELAXATION | 每批播种后的内层松弛次数，与外层迭代分别调节 | 未公开 |

## 三维周期体网格（Periodic_3_mesh_3）

[CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Periodic_3_mesh_3) · [原生](../src/periodic_volume_meshing.cpp) · [Python](../src/sindre_cgal/periodic_volume_meshing.py) · [测试](../tests/test_periodic_volume_meshing.py)。规则网格插值是包装层能力，不计另一个上游算法；不重复非周期 Mesh_3 和周期三角剖分。 本轮仅核对源码与现有用例。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| PM3-MAKE | PM3-MAKE / PM3-SINGLE-PHASE / PM3-TWO-PHASE | 原生新建周期网格，包装提供单相加空域与双材料 | 已公开 |
| PM3-CANONICAL-CUBOID | PM3-CANONICAL-CUBOID / PM3-DOMAIN-ORACLE / PM3-MULTI-DOMAIN | 一般周期正则长方体、通用隐式标签和三种以上材料；当前单位立方体加规则网格阈值不能等价 | 仅支持限定域合同 |
| PM3-CELL-CRITERIA | PM3-CELL-CRITERIA / PM3-FACET-CRITERIA / PM3-SIZING-FIELD | 单元与界面常量条件、按位置或子域评估尺寸场 | 前两项已公开 |
| PM3-FEATURES | PM3-FEATURES / PM3-REFINE | 保护点或曲线特征，以及在已有周期复形上原地细化；重建不是原地细化 | 未公开 |
| PM3-GLOBAL-OPT | PM3-GLOBAL-OPT / PM3-LOCAL-OPT | Lloyd／ODT 与扰动／exude；当前显式禁用扰动和 exude | 未公开 |
| PM3-PERIODIC-COMPLEX | PM3-PERIODIC-COMPLEX / PM3-BUDGET | 单元与界面索引、逐角周期偏移、材料标签，以及顶点预算（中止报错，无部分网格）；非持久可编辑 C3T3 | 已公开 |

## 曲面热法测地距离（Heat_method_3）

[CGAL 6.2.1 公共 API](https://github.com/CGAL/cgal/blob/v6.2.1/Heat_method_3/include/CGAL/Heat_method_3/Surface_mesh_geodesic_distances_3.h) · [本库默认后端](../src/geodesics.cpp) · [原生内蕴后端](../src/intrinsic_heat_geodesics.cpp) · [测试](../tests/test_intrinsic_heat_geodesics.py)。不重复精确最短路，也不把自有实现当作直接 CGAL 绑定。 本轮仅核对源码与现有用例。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| HEAT-DIRECT-SINGLE | HEAT-DIRECT-SINGLE / HEAT-DIRECT-JOINT | 固定版 `Direct` 在原网格估计单源或联合多源；默认 `HeatGeodesicSolver` 是本库实现 | 相近接口存在；CGAL Direct 未公开 |
| HEAT-IDT-SINGLE | HEAT-IDT-SINGLE | 使用 CGAL 内蕴 Delaunay 的单源场 | 已公开 |
| HEAT-IDT-JOINT | HEAT-IDT-JOINT | 固定版原生联合多源场不同于分别求单源再逐点取最小；本库有意不调用原生联合模式，测试约束了避免折叠的产品语义 | 不作为补齐候选 |
| HEAT-IDT-REUSE | HEAT-IDT-REUSE | 原生持久预处理并增删源点后重算，当前原生对象只在单次包装调用内复用 | 无持久内蕴对象 |

## 曲面脊线与脐点（Ridges_3）

[CGAL 6.2.1](https://github.com/CGAL/cgal/tree/v6.2.1/Ridges_3) · [原生](../src/surface_ridges.cpp) · [Python](../src/sindre_cgal/surface_ridges.py) · [测试](../tests/test_surface_ridges.py)。已有抛物柱解析样例；不重复登记 Jet、曲率估计或网格边界。 本轮仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| RID3-MAX | RID3-MAX / RID3-MIN / RID3-CREST | 最大、最小与 crest 脊线，独立原生 kind | 已公开 |
| RID3-ORDER3 | RID3-ORDER3 / RID3-ORDER4 | 三阶／四阶判别；四阶需要上传 P1/P2，不重新做 Jet 拟合 | 已公开 |
| RID3-TYPE-METRICS | RID3-TYPE-METRICS / RID3-SURFACE-TRACE | 类型、强度与锐度，以及原边索引和插值权重；三阶锐度无定义，包装填 0 | 已公开 |
| RID3-UMBILIC-DETECT | RID3-UMBILIC-DETECT / RID3-UMBILIC-TYPE / RID3-UMBILIC-CONTOUR | 原生定位、按邻域分类并返回局部半边环；只依赖曲率与主方向，不是脊线导数流程 | 未公开 |

## 球集皮肤曲面（Skin_surface_3）

[CGAL 6.2.1](https://github.com/CGAL/cgal/tree/v6.2.1/Skin_surface_3) · [原生](../src/skin_surface.cpp) · [Python](../src/sindre_cgal/skin_surface.py) · [测试](../tests/test_skin_surface.py)。和 Alpha Wrap、普通网格布尔不等价；预算失败与拓扑后验是包装保障，不计上游算法。 本轮仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| SKIN3-MESH | SKIN3-MESH / SKIN3-UNION | 正平方半径及 1e−8≤s<1 的皮肤网格；s=1 切换原生球并集专用类 | 已公开 |
| SKIN3-GROW | SKIN3-GROW / SKIN3-SUBDIVIDE | 球增长开关只在 s<1 改变几何；投影式细分不同于线性细分 | 已公开 |
| SKIN3-STAGED | SKIN3-STAGED | 原生可分步保留曲面对象及细分已有提取网格；包装每次一体运行 | 无持久分步对象 |

## 二维最优传输重建（Optimal_transportation_reconstruction_2）

[CGAL 6.2.1](https://github.com/CGAL/cgal/tree/v6.2.1/Optimal_transportation_reconstruction_2) · [原生](../src/transport_reconstruction_2.cpp) · [Python](../src/sindre_cgal/transport_reconstruction.py) · [测试](../tests/test_transport_reconstruction_2.py)。二维散点重建，区别于三维表面重建及折线后处理。 本轮仅源码核对。

| 算法 ID | 模式 ID | 上游合同与本库证据 | 状态 |
|---|---|---|---|
| OTR2-UNIFORM | OTR2-UNIFORM / OTR2-MASSES | 等权或指定正质量；重复坐标合并质量并保留首行映射 | 已公开 |
| OTR2-TARGET | OTR2-TARGET / OTR2-STEPS / OTR2-WASSERSTEIN | 目标顶点数、成功折叠上限与归一化传输代价阈值；先到即停，非 Hausdorff | 已公开 |
| OTR2-RELOCATION-LOCAL | OTR2-RELOCATION-LOCAL / OTR2-RELOCATION-GLOBAL | 逐折叠锚点重定位与独立全局重定位，不同于仅加大局部步数 | 仅局部模式公开 |
| OTR2-SELECTION | OTR2-SELECTION / OTR2-FLIPS / OTR2-RELEVANCE | 随机候选抽样、边翻转开关与相关性过滤阈值 | 三项均未公开调节 |
| OTR2-INDEXED | OTR2-INDEXED / OTR2-STATEFUL | 有效线段与孤点索引／来源输出，以及持久对象的分段继续 | 前者公开 |

## 二维圆核（Circular_kernel_2）

[CGAL 6.2.1 相交声明](https://github.com/CGAL/cgal/blob/v6.2.1/Circular_kernel_2/include/CGAL/Circular_kernel_intersections.h) · [原生](../src/circular_intersections.cpp) · [Python](../src/sindre_cgal/circular_intersections.py) · [测试](../tests/test_circular_intersections.py)。不重复 Arrangement 的插入或查询。 此处仅核对源码与已有用例。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| CK2-CIRCLE-CIRCLE | CK2-CIRCLE-CIRCLE / CK2-LINE-CIRCLE / CK2-ARC-ARC | 原生圆–圆、无限直线–圆及定向圆弧–圆弧。点含重数，弧可能返回重合片段 | 已公开 |
| CK2-LINEARC-LINEARC | CK2-LINEARC-LINEARC / CK2-ARC-CIRCLE / CK2-ARC-LINE / CK2-ARC-LINEARC / CK2-LINEARC-CIRCLE / CK2-LINEARC-LINE | 有限直线段为原生 Line_arc，不等同无限直线；同一对调换参数不另计 | 未独立公开 |
| CK2-ARC-HAS-ON | CK2-ARC-HAS-ON / CK2-ARC-DO-OVERLAP / CK2-ARC-SPLIT / CK2-ARC-MAKE-X-MONOTONE / CK2-ARC-LOCAL-Y-ORDER | 原生点归属、重合谓词、拆弧、x 单调分解、右侧局部纵向次序 | 无相应独立 Python API |

## 三维球面圆核（Circular_kernel_3）

[CGAL 6.2.1 手册](https://github.com/CGAL/cgal/blob/v6.2.1/Circular_kernel_3/doc/Circular_kernel_3/Circular_kernel_3.txt) · [原生](../src/spherical_intersections.cpp) · [Python](../src/sindre_cgal/spherical_intersections.py) · [测试](../tests/test_spherical_intersections.py)。不重复球面剖分与 Nef 区域布尔。 此处仅核对源码与已有用例。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| SK3-SPHERE-SPHERE | SK3-SPHERE-SPHERE / SK3-PLANE-SPHERE / SK3-LINE-SPHERE / SK3-CIRCLE-SPHERE | 原生精确球面核调用；现有用例含相切及重合 | 已公开 |
| SK3-SEGMENT-SPHERE | SK3-SEGMENT-SPHERE | 在已算出的直线交点上做闭区间约束，不是原生 Line_arc_3 通用操作 | 公开包装模式 |
| SK3-CIRCLE-INTERSECTION | SK3-CIRCLE-INTERSECTION / SK3-ARC-INTERSECTION / SK3-TRIPLE-SURFACE | 空间圆与圆或平面等、有限弧、三曲面联合求交；需区分点、重合与空集 | 未独立公开 |
| SK3-MEMBERSHIP | SK3-MEMBERSHIP / SK3-COORDINATE-COMPARE / SK3-ALGEBRAIC-RESULT | 对象归属和有界侧、球坐标精确排序、代数点复用；现有 Python 导出浮点，不是持久精确值 | 未独立公开 |

## 双曲商曲面剖分（Triangulation_on_hyperbolic_surface_2）

[CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Triangulation_on_hyperbolic_surface_2) · [原生](../src/hyperbolic_surface.cpp) · [Python](../src/sindre_cgal/hyperbolic_surface.py) · [测试](../tests/test_hyperbolic_surface.py)。与双曲平面点集及 Periodic_4 固定 Bolza 剖分分开。 此处仅核对源码与已有用例。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| THS2-FACTORY | THS2-FACTORY / THS2-DOMAIN-PAIRING / THS2-CONSTRUCT | 带种子原生基本域工厂、凸域边配对与闭合商曲面构建；当前限精确代表点构成对称八边形及指定粘合 | 限定模式公开 |
| THS2-MAP-ANCHOR | THS2-MAP-ANCHOR | 从带交比的组合图与锚点构建及调整 | 未公开 |
| THS2-DELAUNAY | THS2-DELAUNAY / THS2-EDGE-EDIT | 已有原生谓词加翻边的完整循环与终态校验，不把 make_Delaunay 另计；独立选边、单步检查与翻边未公开 | 完整循环公开 |
| THS2-LIFT-LOCAL | THS2-LIFT-LOCAL / THS2-LIFT-CENTERED | 局部双曲提升与中心化提升；跨接缝局部图幅不等同单个平面网格 | 仅局部公开 |
| THS2-TOPOLOGY | THS2-TOPOLOGY / THS2-VALIDITY | 邻面与共享边数组、原生有效性查询；数组不等同持久 dart 和交比，校验只在内部调用 | 部分公开 |

## 代数核（Algebraic_kernel_d）

[CGAL 6.2.1 源码](https://github.com/CGAL/cgal/tree/v6.2.1/Algebraic_kernel_d) · [本库原生](../src/algebraic_roots.cpp) · [已有测试](../tests/test_algebraic_roots.py)。本轮仅源码核对。代数底层帮助函数、任意维三角剖分及之前两个双曲剖分包不重复计数。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| AKD1-SOLVE | AKD1-SOLVE / AKD1-ENCLOSE-FLOAT | 原生一元实根及重数；浮点保守包围是本库转换，不是原生可调隔离 | 已公开 |
| AKD1-CONSTRUCT | AKD1-CONSTRUCT / AKD1-COUNT / AKD1-COMPARE | 按根序号或隔离区间构造、直接计数、不同多项式实根精确排序 | 未公开 |
| AKD1-APPROX-ABS | AKD1-APPROX-ABS / AKD1-APPROX-REL / AKD1-ISOLATE-AGAINST / AKD1-BOUND-BETWEEN | 指定绝对／相对近似精度、与另一多项式根隔离、寻找分隔有理数 | 未公开 |
| AKD1-POLYNOMIAL | AKD1-POLYNOMIAL / AKD1-SIGN-AT / AKD1-ZERO-AT | 取定义多项式、判另一多项式在该精确根处的符号或是否为零；不可用浮点中点近似替代 | 未公开 |
| AKD2-SOLVE | AKD2-SOLVE / AKD2-LOCATE-COORD / AKD2-COMPARE / AKD2-APPROX / AKD2-SIGN-ZERO | 原生二元有限根系统求解、坐标隔离与排序、近似及判符号；不是通用多元求解 | 未公开 |

## 任意维几何核（Kernel_d）

[CGAL 6.2.1 源码](https://github.com/CGAL/cgal/tree/v6.2.1/Kernel_d) · [本库原生](../src/kernel_d_predicates.cpp) · [已有测试](../tests/test_kernel_d_predicates.py)。本轮仅源码核对。代数底层帮助函数、任意维三角剖分及之前两个双曲剖分包不重复计数。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| KD-AFFINE-RANK | KD-AFFINE-RANK / KD-ORIENT / KD-SIMPLEX-CLOSED / KD-CIRCUMSPHERE-BOUNDED / KD-DIST-COMPARE | 精确有理核的仿射秩、定向、嵌入式闭单纯形包含、与绕向无关的外接球内外及距离比较 | 已公开 |
| KD-LEX-COMPARE | KD-LEX-COMPARE / KD-CIRCUMSPHERE-ORIENTED / KD-HYPERPLANE-SIDE | 通用字典序、带绕向外接球、指定超平面定向侧 | 未直接公开 |
| KD-INTERSECT-TEST | KD-INTERSECT-TEST / KD-INTERSECT-CONSTRUCT | 线性几何对象相交谓词与相交构造，具体支持类型对待进一步核查 | 未公开 |
| KD-SQDIST-VALUE | KD-SQDIST-VALUE / KD-AFFINE-TRANSFORM | 平方距离具体数值与通用仿射核对象操作，距排序不等同取值 | 未直接公开 |

## Bolza 周期双曲剖分（Periodic_4_hyperbolic_triangulation_2）

[CGAL 6.2.1 源码](https://github.com/CGAL/cgal/tree/v6.2.1/Periodic_4_hyperbolic_triangulation_2) · [本库原生](../src/bolza_triangulation.cpp) · [已有测试](../tests/test_bolza_triangulation.py)。本轮仅源码核对。代数底层帮助函数、任意维三角剖分及之前两个双曲剖分包不重复计数。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| BOLZA-BUILD | BOLZA-BUILD / BOLZA-DOMAIN / BOLZA-DUMMY / BOLZA-PROVENANCE | 固定 Bolza 属二周期剖分、基本域限定、保留必要辅助点、重复点和来源行；无独立位置归约或辅助点编辑 | 限定公开 |
| BOLZA-TOPOLOGY | BOLZA-TOPOLOGY / BOLZA-LIFT | 面、邻边和切换周期图幅的数组输出，非原生持久句柄 | 限定公开 |
| BOLZA-INSERT | BOLZA-INSERT / BOLZA-REMOVE / BOLZA-LOCATE / BOLZA-CONFLICT | 原生动态插入、条件删除、带周期变换的定位及冲突区查询 | 未独立公开 |
| BOLZA-DUAL-FACE | BOLZA-DUAL-FACE / BOLZA-DUAL-EDGE / BOLZA-VALID | 原生双曲 Voronoi 角点、跨缝对偶边、有效性；后者只有内部验证 | 未独立公开 |

## 多项式（Polynomial）

[固定 CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Polynomial) · [原生](../src/polynomial_algorithms.cpp) · [现有测试](../tests/test_polynomial_algorithms.py)。本批仅核对源码与现有用例。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| POLY-GCD | POLY-GCD / POLY-SQUARE-FREE | 原生 GCD 及平方自由分解；有理系数和首一化，不等同不可约因式分解 | 精确一元已公开 |
| POLY-MULTI-CONSTRUCT | POLY-MULTI-CONSTRUCT / POLY-MULTI-COEFF / POLY-MULTI-DEGREE / POLY-VAR-ORDER | 多元稠密／稀疏构造、系数访问、次数和变量置换 | 未公开 |
| POLY-INTEGRAL-DIV | POLY-INTEGRAL-DIV / POLY-PSEUDODIV / POLY-CONTENT | 精确除、伪除与一元内容；商和余数不拆为两个算法 | 未公开 |
| POLY-EVAL | POLY-EVAL / POLY-SUBSTITUTE / POLY-HOMOGENEOUS / POLY-TRANSFORM | 精确求值、部分替换、齐次求值及变量变换；不重复精确代数根符号 | 未公开 |
| POLY-RESULTANT | POLY-RESULTANT / POLY-SUBRESULTANTS / POLY-SUBRESULTANTS-COFACTORS / POLY-SUBRESULTANTS-PRINCIPAL / POLY-STURM-HABICHT / POLY-STURM-COFACTORS / POLY-STURM-PRINCIPAL | 原生结式、子结式和 Sturm–Habicht 的不同输出形式 | 结式由 [#56](https://github.com/SindreYang/sindre_cgal/pull/56) 合入 `6e7037c`；[Windows](https://github.com/SindreYang/sindre_cgal/actions/runs/49450001775/job/152220962236)／[manylinux](https://github.com/SindreYang/sindre_cgal/actions/runs/49450001775/job/152220962174) CPython 3.12 安装轮包各通过 2,414 项，合入树与验收树一致，未新增独立同输入 C++ 对照；其余未公开 |

## 几何分类（Classification）

[固定 CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Classification) · [原生](../src/geometry_classification.cpp) · [现有测试](../tests/test_geometry_classification.py)。本批仅核对源码与现有用例。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| CLS-FEATURE-ARRAY | CLS-FEATURE-ARRAY / CLS-POINT-EIGEN / CLS-RF-ETHZ / CLS-RAW | 数值特征、原生点邻域协方差谱、ETHZ 随机森林、逐点类别与未经校准的归一化分数 | 已公开 |
| CLS-POINT-MULTISCALE | CLS-POINT-MULTISCALE / CLS-MESH-FEATURES / CLS-CLUSTER-FEATURES | 多尺度点、网格及聚类级原生特征；输入预算数组不等同内建生成 | 未公开 |
| CLS-RF-OPENCV | CLS-RF-OPENCV / CLS-WEIGHT-MANUAL / CLS-WEIGHT-TRAIN | 可选 OpenCV 后端与加权特征分类器的手调或监督训练，不作为默认依赖 | 未公开 |
| CLS-LOCAL-SMOOTH | CLS-LOCAL-SMOOTH / CLS-GRAPHCUT / CLS-EVALUATION / CLS-MODEL-PERSIST | 分类邻域平滑、图割优化、分类分数评估、ETHZ 模型保存／载入；不重复区域生长 | 未公开 |

## 二维动态点集（Point_set_2）

[固定 CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Point_set_2) · [原生](../src/planar_point_set.cpp) · [现有测试](../tests/test_planar_point_set.py)。本批仅核对源码与现有用例。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| PS2-BUILD | PS2-BUILD / PS2-INSERT / PS2-REMOVE | 动态点集构造和成批增删；同坐标别名共享原生顶点，行号语义为包装保障 | 已公开 |
| PS2-RANGE-TRIANGLE | PS2-RANGE-TRIANGLE / PS2-RANGE-RECTANGLE / PS2-RANGE-CIRCLE | 闭合三角、轴对齐矩形、圆形范围；不等同模糊 KD 搜索 | 前两项已公开 |
| PS2-LOOKUP | PS2-LOOKUP / PS2-NEAREST-QUERY / PS2-NEAREST-SITE | 精确坐标查找、任意查询点或现有顶点分别求邻居；不重复底层 Delaunay | 未公开 |

## 精确线性与二次优化（QP_solver）

[CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/QP_solver)。相关[几何距离](../src/convex_distance.cpp)与[平面优化](../src/sindre_cgal/planar_optimization.py)不提供通用求解器。 本轮仅源码核对。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| QPS-SOLVE-LP | QPS-SOLVE-LP / QPS-SOLVE-QP / QPS-SOLVE-LP-NONNEG / QPS-SOLVE-QP-NONNEG | 通用与专用非负变量的四种原生求解入口；二次项半正定仍属输入前提 | 未公开 |
| QPS-MODEL | QPS-MODEL / QPS-STATUS / QPS-VALUES / QPS-BASIS | 模型行与变量边界、最优／不可行／无界、精确值与目标、基索引 | 未公开 |
| QPS-CERT-OPT | QPS-CERT-OPT / QPS-CERT-INFEAS / QPS-CERT-UNBOUND / QPS-VERIFY | 三种结果证书及对所给模型复验；布尔验证不能代替返回证书 | 未公开 |
| QPS-PRICING | QPS-PRICING / QPS-ITERATIONS | 配置选元策略及返回迭代计数，不计日志 | 未公开 |

## 二维流线（Stream_lines_2）

[CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Stream_lines_2)。[绑定](../src/streamline_tracing.cpp)、[包装](../src/sindre_cgal/streamlines.py)、[测试](../tests/test_streamline_tracing.py)。不计绘图或内部 Delaunay。 本轮仅源码核对。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| SL2-RK2 | SL2-RK2 / SL2-EULER | 中点 RK2 和 Euler 积分方式；当前步长近似弧长 | 仅 RK2 公开 |
| SL2-GRID-FIELD | SL2-GRID-FIELD / SL2-IRREGULAR-FIELD | 规则网格双线性与不规则点自然邻域插值 | 仅规则网格公开 |
| SL2-SEEDED-TRACE | SL2-SEEDED-TRACE | 指定种子和方向，按边界、停滞、预算或近回环停止 | 包装已公开 |
| SL2-FARTHEST-PLACEMENT | SL2-FARTHEST-PLACEMENT / SL2-GLOBAL-DENSITY / SL2-LOCAL-DENSITY / SL2-SATURATION | 原生最远空隙布线、全局间隔、局部密度与覆盖阈值；不同于单条追踪或采样间距 | 未公开 |

## 静态正交搜索（SearchStructures）

[CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/SearchStructures)。[一维区间跳表](../src/interval_index.cpp)、[批量盒相交](../src/box_intersection.cpp)及普通近邻查询不是以下接口。点刺查询只有组合，维数便捷类型和 payload 不另计。 本轮仅源码核对。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| SSTR-RANGE-WINDOW | SSTR-RANGE-WINDOW | 静态点集轴正交半开窗口 | 未公开 |
| SSTR-SEGMENT-WINDOW | SSTR-SEGMENT-WINDOW / SSTR-SEGMENT-ENCLOSING | 静态半开区间盒查相交与包含整窗口；两个谓词不同 | 未公开 |
| SSTR-MIXED-LAYERS | SSTR-MIXED-LAYERS | 各轴混合使用 range/segment tree 进行点与区间谓词查询 | 未公开 |

## 三维标记网格复形（SMDS_3）

[固定 CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/SMDS_3)。当前体网格接口仅导出静态数组；[四面体关联](../src/tetrahedral_complex.cpp)及[测试](../tests/test_tetrahedral_complex.py)不等于持久对象。 本轮仅核对源码。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| SMDS3-CELLS | SMDS3-CELLS / SMDS3-FACETS / SMDS3-INCIDENCE | 标记单元及子域、界面及面片、静态邻接；未公开实时索引查询 | 已有静态输出 |
| SMDS3-EDGES | SMDS3-EDGES / SMDS3-CORNERS / SMDS3-VERTEX-INDEX | 带标签的特征边与角点、顶点分层维度及索引；普通边关联不是特征标记 | 未公开 |
| SMDS3-EDIT-MEMBERSHIP | SMDS3-EDIT-MEMBERSHIP / SMDS3-FAR-POINTS / SMDS3-VALID / SMDS3-REBUILD | 增删标记、远支撑点、检查原生复形、从三角支撑重建带标记对象；非网格生成或重网格 | 未独立公开 |

## 组合地图（Combinatorial_map）

[固定 CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Combinatorial_map)。主线没有独立接口；半边的 Euler 编辑和曲面拓扑查询不等同任意维组合地图。 本轮仅核对源码。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| CMAP-CELL-ORBIT | CMAP-CELL-ORBIT / CMAP-CELL-CONSTRUCT | β 轨道与胞腔关联，构造基本组合胞腔 | 未公开 |
| CMAP-SEW | CMAP-SEW / CMAP-UNSEW / CMAP-CELL-REMOVE / CMAP-CELL-INSERT | 按维度进行带前置条件的粘合、分离、删除和插入 | 未公开 |
| CMAP-VALID | CMAP-VALID / CMAP-ATTRIBUTE-EDIT | β 及属性不变量检查、胞腔属性随拆合的维护 | 未公开 |

## 线性胞腔复形（Linear_cell_complex）

[固定 CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Linear_cell_complex)。[原生六面体绑定](../src/hexahedral_complex.cpp)与[已有测试](../tests/test_hexahedral_complex.py)；不重复纯组合粘合。 本轮仅核对源码。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| LCC-HEX-BUILD | LCC-HEX-BUILD / LCC-FACET-SEW-GEO / LCC-HEX-INCIDENCE | 原生六面体、几何重合相反面缝合与索引邻接输出；不是可编辑对象 | 限定静态接口 |
| LCC-EMBEDDED | LCC-EMBEDDED / LCC-BUILD-OTHER / LCC-TRI3-IMPORT | 一般点嵌入和不同拓扑／环境维、其他基本体、三角剖分导入 | 未公开持久能力 |
| LCC-BARYCENTER | LCC-BARYCENTER / LCC-INSERT-EDGE-GEO / LCC-INSERT-FACET-GEO / LCC-DUAL-GEO / LCC-VALID-GEO | 胞腔重心、在边／面插几何点、带位置的对偶、原生嵌入有效性 | 无独立接口 |

## 广义地图（Generalized_map）

[固定 CGAL 6.2.1 模块](https://github.com/CGAL/cgal/tree/v6.2.1/Generalized_map)。只计比组合地图增加的拓扑合同。 本轮仅核对源码。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| GMAP-ALPHA | GMAP-ALPHA / GMAP-FREE-BOUNDARY | α 对合导航与约束；固定点语义表示相应维度自由边界 | 未公开 |
| GMAP-ORIENTABILITY | GMAP-ORIENTABILITY / GMAP-NONORIENTABLE | 整体可定向判断、允许 Möbius 等不可定向附接；不重复计普通缝合 | 未公开 |

## 数值支撑范围（Number_types、Algebraic_foundations）

- [固定 Number_types 手册](https://github.com/CGAL/cgal/blob/v6.2.1/Number_types/doc/Number_types/NumberTypeSupport.txt)：整数、浮点、精确有理数与区间类型是已有几何算法的数值载体，不登记独立几何模式。根的保守包围、[多项式精确系数](../src/polynomial_algorithms.cpp)及[凸包间距离](../src/convex_distance.cpp)已在其对应算法中计数。不声称所有可选 C++ 数值类型均可从 Python 直接使用。
- [固定 Algebraic_foundations 手册](https://github.com/CGAL/cgal/blob/v6.2.1/Algebraic_foundations/doc/Algebraic_foundations/Algebraic_foundations.txt)：traits、数值转发和系数适配不重复计入多项式与代数核。扩展欧几里得、整数幂、CRT 等是数字工具而非这些 traits 本身；无独立几何接口，保留为非优先候选，不登记新 ID。

## 历史排除范围核对

以下 11 包仍按用户已确认范围排除。此次只复核 CGAL 6.2.1 源码或手册，不新增模式 ID、绑定、测试或依赖，不计入验收。

| 包 | 固定上游证据 | 排除依据 |
|---|---|---|
| Polygonal_surface_reconstruction | [手册](https://github.com/CGAL/cgal/blob/v6.2.1/Polygonal_surface_reconstruction/doc/Polygonal_surface_reconstruction/Polygonal_surface_reconstruction.txt) | 多边形假设经混合整数优化选为分片平面水密表面；文档同时列 GLPK 和 SCIP，不引入求解器依赖。 |
| Kinetic_space_partition | [手册](https://github.com/CGAL/cgal/blob/v6.2.1/Kinetic_space_partition/doc/Kinetic_space_partition/Kinetic_space_partition.txt) | 支撑平面内传播凸多边形并生成凸胞腔，可输出线性胞腔复形；已核对 LCC 不等于已实现 Kinetic 划分。 |
| Kinetic_surface_reconstruction | [手册](https://github.com/CGAL/cgal/blob/v6.2.1/Kinetic_surface_reconstruction/doc/Kinetic_surface_reconstruction/Kinetic_surface_reconstruction.txt) | 检测和规则化平面后做 Kinetic 划分与最小割；不计作 Poisson、Alpha Wrap 或独立 Kinetic 划分。 |
| Convex_hull_d | [手册](https://github.com/CGAL/cgal/blob/v6.2.1/Convex_hull_d/doc/Convex_hull_d/Convex_hull_d.txt) | 自 4.6 弃用，上游建议 dD Triangulations；现有二维、三维凸包不替代此接口。 |
| Surface_mesher | [手册](https://github.com/CGAL/cgal/blob/v6.2.1/Surface_mesher/doc/Surface_mesher/Surface_mesher.txt) | 自 6.0 弃用，上游推荐 Mesh_3；不将旧隐式曲面入口重复记为 Mesh_3 的模式。 |
| Point_set_3 | [头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Point_set_3/include/CGAL/Point_set_3.h) | 点、法线及自定义属性容器；不排除 Point_set_processing_3 的独立去离群、采样等算法。 |
| STL_Extension | [头文件](https://github.com/CGAL/cgal/blob/v6.2.1/STL_Extension/include/CGAL/Compact_container.h) | C++ 容器、迭代器及命名参数支撑；不单列几何模式。 |
| Solver_interface | [头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Solver_interface/include/CGAL/Eigen_solver_traits.h) | 线性代数后端 traits；不是 QP_solver，不排除使用该后端的独立几何求解。 |
| Property_map | [头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Property_map/include/CGAL/property_map.h) | 属性映射模型和适配器；返回索引或标签的算法继续归其所属包。 |
| Circulator | [头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Circulator/include/CGAL/circulator.h) | 循环访问迭代器适配器；不排除独立拓扑算法。 |
| Stream_support | [头文件](https://github.com/CGAL/cgal/blob/v6.2.1/Stream_support/include/CGAL/IO/io.h) | 流模式与序列化支撑；不作为独立几何算法。 |

## BGL 公共图算法（部分核对）

仅登记具独立用途的图算法，不重复计 PMP 网格连通分量、CGAL 图 traits，或二维折线简化。目前仅核对源码，不算双平台验收。纯 Boost 图算法转发不计，连续测地线不算半边路径。

| 算法 ID | 模式 ID | 证据 | 状态 |
|---|---|---|---|
| BGL-ALPHA-EXP | BGL-ALPHA-EXP / BGL-ALPHA-EXP-CSR | [alpha-expansion](https://github.com/CGAL/cgal/blob/v6.2.1/BGL/include/CGAL/boost/graph/alpha_expansion_graphcut.h) 使用多标签一元与二元代价，核对默认 Boost 邻接表和 CSR 模式 | 独立候选；不等同已有 SDF 分割 |
| BGL-SPLIT-POLYLINES | BGL-SPLIT-POLYLINES / BGL-SPLIT-POLYLINES-TERMINALS | [按图拆折线](https://github.com/CGAL/cgal/blob/v6.2.1/BGL/include/CGAL/boost/graph/split_graph_into_polylines.h) 走访边生成最大折线，可增加终止点条件 | 独立候选；不等同 [现有折线处理](../src/sindre_cgal/polylines.py) |
| BGL-SELECTION-REGULARIZE | BGL-SELECTION-REGULARIZE | [面选区边界规则化](https://github.com/CGAL/cgal/blob/v6.2.1/BGL/include/CGAL/boost/graph/selection.h)限制图切为选区邻域，几何输入和输出不同于通用标签图切 | 候选缺口 |
| BGL-SELECTION-DISK | BGL-SELECTION-DISK | [面选区拓扑圆盘测试](https://github.com/CGAL/cgal/blob/v6.2.1/BGL/include/CGAL/boost/graph/selection.h)判断局部面选区，不等于整网格流形性或连通性 | 候选缺口 |

## 模数算术与通用工具范围

- [Modular_arithmetic](https://github.com/CGAL/cgal/blob/v6.2.1/Modular_arithmetic/doc/Modular_arithmetic/Modular_arithmetic.txt) 的 Residue 与 Modular_traits 是代数数值支撑，手册的模筛是示例，不是独立几何入口。无新增模式，不重复计入多项式结式。
- [Miscellany](https://github.com/CGAL/cgal/blob/v6.2.1/Miscellany/doc/Miscellany/Miscellany.txt) 的计时、内存统计、哈希映射与并查集是通用 C++ 工具，不等于带几何输入输出的网格连通算法。无新增模式。
