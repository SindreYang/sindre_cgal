<!-- sindre_cgal: stable CGAL expansion -->
# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

- README 可直接进入中文在线手册，按 CGAL 与 Python 名称查询，并浏览 1.1.0 的模块示例。
- 按算法领域整理原生 C++ 源文件与回归测试；共享头文件和固定版本的 CMake 补丁分别归档。Python 导入、算法实现、扩展目标和发布版本保持不变。

## [1.1.0]

- 修正 Windows 的 CMake 换行行为：流线和四面体原版头的补丁结果现在按固定 LF 字节写入，保留算法及原有双重 SHA256 检查。

- 合入 CGAL 6.2.1 扩展批次，包括空间查询、点云与网格处理等。780 是此次集成清单条目数，不代表 780 个独立算法均有官方对照。
- Windows x64 与 Linux x86_64 仅发布与同一冻结提交匹配的已验收 wheel；源码及重建步骤见 [对应源码说明](docs/github-release.md)。

- 点集平面区域生长支持原生球形邻域，默认仍使用 K 近邻。

- Loop 三角网格细分可选保留原几何，以原生线性中点细分代替平滑。

- 新增二维线段 AABB 索引 `SegmentAABBTree2`，支持批量查询并保留原线段编号。

- 点集平面区域生长支持按原输入行顺序选择种子，默认仍按拟合质量排序。

- AABB 支持返回正向无限射线的全部原始面号与相交几何。

- AABB 有限线段查询可返回原始面号及交点或重合段；默认仍只返回面号。

- 有序边界补面支持以环外邻面第三点引导原生 3D 三角剖分。

- AABB 射线查询支持快速返回任意命中的原始面号，也可获取相交几何；不保证最近命中。

- AABB 最近射线查询支持按原始面号显式排除三角面；不指定时保持原先行为。

- 新增 `stitch_mesh_border_pairs`，只按严格反向重合端点缝合显式指定的互不相邻边对。

- `remesh_tetrahedra` 支持按输入顶点索引固定指定点，默认行为不变。

- 新增 `fill_and_fair_mesh_hole`，仅平滑单孔补片的新增内部顶点，单独返回平滑状态；原补洞接口不变。

- `fill_mesh_hole` 新增可选的 `use_delaunay` 开关以禁用 3D Delaunay 补洞搜索；默认行为不变。

- 新增 `boolean_mesh_mesh_multi`，共享一次精确共细化并区分未请求、失败及成功空结果。

- 新增 `repair_almost_degenerate_faces`：可选择初始面，返回 CGAL 的修复完成状态。

- 新增 `corefine_meshes`，对两份三角网格沿交线共同细化并返回两份表面，不改变布尔运算。

- `fill_mesh_hole` 支持以原始坐标单位指定平面拟合距离阈值；默认策略不变。

- 新增一元多项式精确结式查询 `get_polynomial_resultant`，保留有理精度。

- `get_mesh_skeleton_graph` 新增仅关键字参数 `max_iterations` 和 `area_variation_factor`，用于控制 CGAL 曲线骨架收敛；默认行为不变。

- 曲面近似支持原生 CGAL L2 点到代理平面指标；默认 L2,1 法向指标不变。

- `trimesh_remesh` 支持 CGAL 原生曲率自适应尺寸场，新增最小/最大目标边长与误差参数；保留均匀模式的零迭代和零目标边长；不接受负尺寸。加强输入拓扑和约束边前置条件校验，避免静默丢面或修改冻结边。

- 新增封闭三角网格的原生体域绕序判定，不修复或修改输入。

- 新增原生 Hausdorff 阈值判定，支持单向与双向，保留原距离估计 API。

- 新增有序三维边界补片，无需原网格，输出原输入点索引，不增加顶点。

- 新增沿平面细化网格，保留两侧及共用交线，不切开、不封口。
- 平面表面裁剪支持 `keep_coplanar=False` 排除共面部分；默认与实体封口行为不变。

- 新增按目标数量从点云选取原始行号的 Poisson 消除，支持保留渐进顺序。
- 点云去噪支持设置 CGAL 最大剔除百分比（整点取整），原距离阈值与默认行为不变。

- `segment_mesh(..., output_cluster_ids=True)` 可返回 CGAL 聚类标签，不再把同一聚类按连通区域拆分；默认分区方式不变。

- 曲面分割请求的聚类数超过有效分数种类时，直接报错而不是进入不可完成的原生聚类初始化。

- 尺度空间曲面重建增加原生二次 Jet 平滑选项；保留默认加权 PCA 和原始顶点行索引。
- 新增二维多轮廓奇偶修复，支持带孔和相交分量；保留现有单环规则。

- 增加非流形三角面集合拆分，保留面行和绕序并返回每个顶点的原始索引。
- `ExactGeodesicSolver` 支持按原始三角面行号和重心坐标查询精确曲面最短路径，不依赖三维点投影。
- 网格简化新增 `target_face_count`，可按目标面数停止；原有按边数比例简化的行为不变。
- 新增按三角面共边邻域识别连续平面的 `shape_detection.detect_mesh_planes`，保留输入面的原始顺序。
- 新增 `point_geometry.coplanar_hull_indices`，以原始点索引返回三维共面凸包的开口三角面；旧三维凸包仍要求体积。
- 二维共形三角剖分支持 `criterion="gabriel"`；不指定时仍使用 Delaunay 准则。

- 折线最近点查询在读取坐标前拒绝无效列宽及非有限值，保留二维/三维混合及已成形空数组的原合同。

- 曲面形变的 SRE-ARAP 模式可调原生旋转平滑权重，默认结果不变。
- 三角面 AABB 树支持正向无限射线最近交点查询，保留原始面号及共面重合线段。
- 直骨架挤出新增 `downward=True`，可在保持内收、外扩或垂直坡度的同时向地面以下挤出；默认向上行为不变。
- Catmull–Clark 新增 `preserve_geometry=True`，使用 CGAL 原生线性细分，不平滑原顶点，默认行为不变。
- 曲面展平的 ARAP 模式可用 `arap_lambda` 调整保角与保形的权衡，省略时沿用原默认值。
- Add optional integer pixel indices to 2D snap rounding; physical centers remain the default.
- 三角形包络增加批量查询投影顶点的源三角面索引，原投影结果字段不变。
- 二维 Nef 集合增加精确的空集与全平面判断，保留低维部分及开边界语义。

- 二维自然邻域插值新增原生二次模式，使用调用者提供的标量站点梯度，默认线性模式不变。
- 可批量区分点在二维带孔多面域的内部、边界和外部。
- 二维无孔闭环点分类新增可选有向侧；默认内外判定不变。
- 为二维多边形广义重心坐标增加 `policy="fast"`，保留边界处理和默认精确策略。
- 新增二维简单环 y 单调性查询，使用 CGAL 原生精确谓词，不生成分区。
- 二维可见域支持选择旋转扫描或无孔简单多边形原生算法，默认三角扩展不变。
- 新增 Minkowski 和的显式完整卷积策略，默认约简卷积及带孔输入行为不变。
- 二维联合折线可按全网唯一顶点数提前停止，继续遵守距离与拓扑限制。
- 增加二维点集凸包原始行号查询，保留确定顺序并明确退化输入行为。

## [1.0.1]

- 布尔运算无法生成流形结果时抛出异常，不再与合法空网格混淆；新增官方原始夹具的 C++/Python 结果对照。

- 增加可并行的原生算法隔离进程池，单任务崩溃或超时只回收对应进程。

## [1.0.0]

- PyPI 发行名为 `sindre-cgal`，Python 导入名为 `sindre_cgal`，不覆盖 COMPAS 上游。
- 新增官方 PyPI 可信发布流程及公开 Python API 参考。

- Pin CGAL 6.2.1 with the official SHA256 and versioned source directory.
- Replace deprecated surface_intersection with intersection_polylines.
- Add 3D Alpha Wrap for triangle soups and validation tests.

- Add native triangle-soup self-intersection detection and autorefinement with snap rounding.

### Added

* 扩充原生 CGAL NumPy 几何接口，包括精确平面/空间集合和圆曲面求交、二维与高维剖分、点云处理、曲面修复与分区、多材料和周期体网格；见 [功能台账](docs/stable-cgal-coverage.md)。
* 为输入前置条件、退化边界、精度、来源索引与真实模型补充原生测试，按 Windows/Linux x64 CPython 3.12 集中验收。

* Added the exact geodesics example (`docs/examples/example_geodesics_exact.py`) with screenshot.
* Restored the developer guide as Markdown pages (`docs/devguide.md`, `docs/devguide/`) and added it to the nav.
* Documented source installation with conda, uv and pixi in `docs/installation.md`.

### Changed

* `exact_geodesic_distances_from_points` and `ExactGeodesicSolver.solve_from_points` accept a list of points (e.g. `compas.geometry.Point`), not only an array.
* `isolines` accepts the scalar values directly, in addition to a vertex attribute name.

### Removed

## [0.9.5] 2026-07-22

### Added

* Added `protect_boundary`, `protect_sharp_edges_angle_deg`, and `keep_points` parameters to `compas_cgal.meshing.trimesh_remesh`. `protect_boundary` constrains all boundary edges (no split/collapse/flip) so an open mesh's border curve — including sharp corners — is preserved verbatim instead of being re-sampled to `target_edge_length`; `protect_sharp_edges_angle_deg` marks interior edges whose dihedral angle ≥ the threshold as constrained (`0.0` disables interior-feature detection); `keep_points` (an Nx3 array) pins only the mesh vertices coincident with the given points (matched by coordinate within tolerance, via `vertex_is_constrained_map`), so specific vertices — e.g. the four corners of an open patch — survive while the rest of the boundary is still re-sampled.
* Reworked `docs/examples/example_meshing.py` / `.md` to demonstrate all three boundary modes on the RhinoVault shell side by side (default, `protect_boundary=True`, and `keep_points` with the four corners), replacing the example image.
* Added `compas_cgal.straight_skeleton_2.extrude` wrapping CGAL's `extrude_skeleton`, turning a 2D polygon (optionally with holes) into a closed 3D roof mesh, with control over roof pitch via taper `angles` or straight skeleton `weights` and an optional `maximum_height`. Internally coplanar extrusion faces are merged into polygons (via `remesh_planar_patches`) to recover the true roof planes, and `extrude` returns a `(mesh, lines)` tuple: a triangulated, ready-to-display mesh (so non-convex roof faces render correctly) and the roof outline (eaves, hips and ridges) as a list of `compas.geometry.Line`.
* Added the `extrude_straight_skeleton` binding in `src/straight_skeleton_2.cpp` / `.h`.
* Added `docs/examples/example_straight_skeleton_2_extrude.py` and `.md` (with image `docs/assets/images/example_straight_skeleton_2_extrude.png`) demonstrating roof generation for a few corner cases — a footprint without holes, one with a single hole, and one with multiple holes — and wired the example into the Examples nav in `mkdocs.yml`.
* Added `tests/test_straight_skeleton_2_extrude.py` covering the default roof (mesh + outline), angle-driven height, height truncation, single and multiple holes, and the weights/angles exclusivity check.
* Declared runtime dependencies in `pyproject.toml`: `numpy>=1.24` and `compas>=2.15,<3` (previously undeclared, leaving installs to fail at import time on clean environments).
* Added `docs/examples/example_measure.md` documenting `mesh_area`, `mesh_volume`, and `mesh_centroid` so the measure example renders alongside the others.
* Added image reference in `docs/examples/example_isolines.md` and added `Measure: examples/example_measure.md` to the Examples nav in `mkdocs.yml`.
* Added `docs/examples/example_booleans_with_edges.md` and `example_booleans_with_face_source.md` (with their images) covering the corefinement intersection-edge and face-source-tracking variants of the boolean operations; both wired into the Examples nav.
* Added `docs/examples/example_boolean_difference_mesh_meshes.md` (CSG drilled rounded cube) and its Examples nav entry.
* Added `data/flat_star_disk_irregular_rim.off` — a flat synthetic fixture whose irregular boundary sampling exposes multi-source heat-method normalization errors against a dependency-free euclidean truth (on a flat mesh the euclidean distance to the nearest source is exact in the near band and a hard lower bound everywhere), plus the regression test `tests/test_geodesics.py::test_heat_geodesic_multisource_boundary_sources` that fails on the previous backend.
* `heat_geodesic_distances`, `HeatGeodesicSolver`, `geodesic_isolines`, and `geodesic_isolines_split` now accept a `compas.datastructures.Mesh` directly, in addition to the `(vertices, faces)` tuple — both input shapes are declared via `@overload` and coerced through one internal `_as_vertices_faces` seam.

### Fixed

* Fixed `docs/examples/example_projection.py` imports: `project_mesh_on_mesh`, `project_points_on_mesh`, `pull_mesh_on_mesh`, and `pull_points_on_mesh` were incorrectly imported from `compas_cgal.meshing` instead of `compas_cgal.projection`, causing `ImportError` for anyone running the example.
* Fixed multi-source geodesic distances collapsing near the source set: `heat_geodesic_distances`, `HeatGeodesicSolver`, `geodesic_isolines`, and `geodesic_isolines_split` now use an own Eigen implementation of the heat method (Crane et al. 2017) with a Dirichlet-constrained Poisson step instead of CGAL's `Heat_method_3`, whose `value_at_source_set` normalizes the Poisson potential through `min_s |phi(i) - phi(s)|` — a distance between *values* that folds every vertex whose potential lands inside the source-value spread (seeding all 508 boundary vertices of the new fixture read 0.54x the true distance in the near band, with 83% of band vertices below the euclidean lower bound). Distances are now exactly 0 at sources, non-negative, and accurate for arbitrary source sets; single-source results are unchanged within discretization error. Empty source sets now raise `ValueError` and meshes with a connected component containing no source raise `RuntimeError` (both previously returned meaningless values). The docstring claim that the intrinsic-Delaunay variant was used has been dropped (the binding instantiated the class default, `Direct`).

### Changed

* Bumped `nanobind` build-system requirement from `>=1.3.2` to `>=2.12` to fix `refined_delaunay_mesh` (and other `Eigen::Ref` overloads) raising `TypeError: incompatible function arguments` when called with `numpy>=2.4.0`.
* Extended `[tool.cibuildwheel] test-requires` to `numpy>=2.4` and `compas>=2.15,<3` so the wheel test job exercises the post-2.4 ndarray ABI on every build.
* Applied `ruff format` to `docs/examples/example_booleans_with_face_source.py`, `docs/examples/example_isolines.py`, `tasks.py`, and `tests/test_booleans.py` so the working tree is clean for the next `invoke release` run.

### Removed


## [0.9.3] 2026-04-27

### Added
* Added `compas_cgal.isolines.isolines` for extracting isoline polylines from vertex scalar fields.
* Added  `compas_cgal.skeletonization.mesh_skeleton_with_mapping`
- `HeatGeodesicSolver` class with precomputation for repeated queries
- `heat_geodesic_distances` function for single-shot usage
    - uses CGAL Heat_method_3 with intrinsic Delaunay triangulation
    - ~30% faster than `libigl` heat in `compas_slicer` workflow

- Added `simplify_polyline` and `simplify_polylines` functions for polyline simplification using Douglas-Peucker algorithm
- Added `closest_points_on_polyline` function for batch closest point queries on polylines


### Changed
* Added optional surface meshing parameters (`sm_angle`, `sm_radius`, `sm_distance`) to `compas_cgal.reconstruction.poisson_surface_reconstruction` for controlling mesh quality and density.
* Upgraded cibuildwheel manylinux image from `manylinux2014` to `manylinux_2_28` for scipy wheel compatibility.

  - `subdivision`: pass-by-value → Eigen::Ref<const> (3 functions)
  - `straight_skeleton_2`: const& → Eigen::Ref<const> (8 functions)
  - `triangulation`: added const to all Eigen::Ref params (3 functions)
  - `meshing`: removed extra & and added const (7 functions)

### Removed


## [0.9.1] 2025-06-26

### Added

* Added `compas_cgal.meshing.trimesh_dual`.
* Added `compas_cgal.meshing.project_mesh_on_mesh`.
* Added `compas_cgal.meshing.project_points_on_mesh`.
* Added `compas_cgal.meshing.pull_mesh_on_mesh`.

### Changed

* Changed `compas_cgal.meshing.mesh_remesh` to `compas_cgal.meshing.trimesh_remesh`.

### Removed


## [0.9.0] 2025-04-18

### Added

### Changed

### Removed


## [0.8.0] 2025-03-24

### Added

* Tests from 2D straight skeleton module.

### Changed

* Added polygon with holes offset test.

### Removed

* Profiling dependency and decorators from examples.


## [0.7.7] 2025-03-20

### Added

* Added GitHub release action.

### Changed

* Split binding into separate dynamic libraries.
* The documentation contribution guide has been updated based on the single-file and single dynamic library build process.
* Example images in the documentation have been updated.
* The Python/C++ module name has been changed from `name_ext` to `_name`.

### Removed


## [0.7.6] 2025-03-19

### Added

### Changed

* Temp remove reconstruction and 2D skeleton to fix memory problems during conda build for windows.

### Removed


## [0.7.5] 2025-03-19

### Added

### Changed

### Removed


## [0.7.4] 2025-03-19

### Added

* Added build flags for file size reduction in `CMakeLists.txt`.

### Changed

* Precompiled header is optional and set to OFF to reduce deployment built size.
* Moved `compas.h` module specific headers to the individual source files.

### Removed

* Remove unnecessary headers from `compas_cgal.h`.
* Remove `reconstruction.h` and `reconstruction.cpp`.
* Remove `straight_skeleton_2.h` and `straight_skeleton_2.cpp`.


## [0.7.3] 2025-03-18

### Added

### Changed

* Nanobind integration.

### Removed

* Files related to pybind11.


## [0.7.2] 2024-10-29

### Added

* Added recipe hasher.
* Added `scip` to dev install instructions in README.md
* Added `compas_cgal.straight_skeleton_2.offset_polygon_with_holes`.

### Changed

* Changed name of `compas_cgal.straight_skeleton_2.create_interior_straight_skeleton` to `interior_straight_skeleton`
* Changed name of `compas_cgal.straight_skeleton_2.create_interior_straight_skeleton_with_holes` to `interior_straight_skeleton_with_holes`
* Changed name of `compas_cgal.straight_skeleton_2.create_offset_polygons_2` to `offset_polygon`
* Changed name of `compas_cgal.straight_skeleton_2.create_weighted_offset_polygons_2` to `weighted_offset_polygon`
* Changed version to `scip=9.0.0` for windows.

### Removed

* Removed optional support for GLPK for polygonal surface reconstruction.

## [0.7.1] 2024-09-26

### Added

### Changed

* Changed the return values of `compas_cgal.straight_skeleton_2.create_interior_straight_skeleton` and `compas_cgal.straight_skeleton_2.create_interior_straight_skeleton_with_holes`.
* Changed the return values of `compas_cgal.create_interior_straight_skeleton`.

### Removed

## [0.7.0] 2024-05-14

### Added

* Added `compas_cgal.straight_skeleton_2.create_interior_straight_skeleton`.
* Added `compas_cgal.straight_skeleton_2.create_interior_straight_skeleton_with_holes`.
* Added `compas_cgal.straight_skeleton_2.create_offset_polygons_2_inner`.
* Added `compas_cgal.straight_skeleton_2.create_offset_polygons_2_outer`.
* Added `compas_cgal.straight_skeleton_2.create_weighted_offset_polygons_2_inner`.
* Added `compas_cgal.straight_skeleton_2.create_weighted_offset_polygons_2_outer`.

### Changed

### Removed

## [0.6.0] 2024-02-01

### Added

* Added `compas_cgal.reconstruction.poission_surface_reconstruction`.
* Added `compas_cgal.reconstruction.pointset_outlier_removal`.
* Added `compas_cgal.reconstruction.pointset_reduction`.
* Added `compas_cgal.reconstruction.pointset_smoothing`.
* Added `compas_cgal.reconstruction.pointset_normal_estimation`.
* Added `compas_cgal.skeletonization.mesh_skeleton`.
* Added `compas_cgal.subdivision.mesh_subdivision_catmull_clark`.
* Added `compas_cgal.subdivision.mesh_subdivision_loop`.
* Added `compas_cgal.subdivision.mesh_subdivision_sqrt3`.
* Added `compas_cgal.triangulation.refined_delaunay_mesh`.

### Changed

* Moved main include types like `Point`, `Vector`, `Polyline` and etc. to the `compas` namespace.

### Removed

## [0.5.0] 2022-10-07

### Added

* Support to python 3.10.
* Added Changelog check in PRs.
* Exposing mesh `compas_cgal.booleans.split` function.

### Changed

* Updated github workflow.

### Removed

## [0.4.0] 2022-01-20

### Added

* Added type annotations.
* Added dimension checks to trimesh setters.
* Added `compas_cgal.measure.volume`.
* Added `compas_cgal.subdivision.catmull_clark`.

### Changed

### Removed

## [0.3.0] 2021-12-14

### Added

* Added `compas_cgal.booleans.boolean_union`.
* Added `compas_cgal.booleans.boolean_difference`.
* Added `compas_cgal.booleans.boolean_intersection`.
* Added `compas_cgal.intersections.intersection_mesh_mesh`.
* Added `compas_cgal.meshing.remesh`.
* Added `compas_cgal.slicer.slice_mesh`.
* Added `compas_cgal.triangulation.delaunay_triangulation`.
* Added `compas_cgal.triangulation.constrained_delaunay_triangulation`.
* Added `compas_cgal.triangulation.conforming_delaunay_triangulation`.

### Changed

### Removed
