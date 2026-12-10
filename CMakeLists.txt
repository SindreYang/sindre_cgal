cmake_minimum_required(VERSION 3.15...3.26)

project(cgal_wrapper LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_BUILD_TYPE Release)
set(CMAKE_CXX_FLAGS_DEBUG "")

# =====================================================================
# Set this flag to ON for developing to reduce build time.
# Set this flag to OFF for publishing for file size reduction.
# =====================================================================
option(ENABLE_PRECOMPILED_HEADERS "Enable precompiled headers for the build" OFF)


# =====================================================================
# Set maximum heap size for MSVC
# =====================================================================

if(MSVC)
    # 精确谓词的区间过滤依赖可变舍入模式；架构由 runner/wheel 工具链决定。
    add_compile_options(/Zm1200 /fp:strict)
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    add_compile_options(-frounding-math)
endif()

# =====================================================================
# Build size reduction.
# =====================================================================

if (NOT ENABLE_PRECOMPILED_HEADERS)
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
    if(MSVC)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /O1") # Optimize for size on MSVC
    else()
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Os") # Optimize for size on GCC/Clang
    endif()
endif()

# =====================================================================
# Dependencies
# =====================================================================
include(ExternalProject)

# Define source directories for external dependencies
set(EXTERNAL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/external")
set(SINDRE_CGAL_VERSION "6.2.1")
set(CGAL_SOURCE_DIR "${EXTERNAL_DIR}/cgal-${SINDRE_CGAL_VERSION}")
set(BOOST_SOURCE_DIR "${EXTERNAL_DIR}/boost")
set(EIGEN_SOURCE_DIR "${EXTERNAL_DIR}/eigen")

# Create a custom target for all external dependencies
add_custom_target(external_downloads ALL)

# ========================================================================
# CGAL
# ========================================================================
# ExternalProject may create empty source directories during configuration.
if(NOT EXISTS "${CGAL_SOURCE_DIR}/include/CGAL/version.h")
    message(STATUS "Downloading CGAL...")
    ExternalProject_Add(
        cgal_download
        URL https://github.com/CGAL/cgal/releases/download/v${SINDRE_CGAL_VERSION}/CGAL-${SINDRE_CGAL_VERSION}.zip
        URL_HASH SHA256=eebd737d9b7f0199647ba5c1f9f6c7a3d0651aacef9c2fd4dedc52da6c25edbe
        SOURCE_DIR "${CGAL_SOURCE_DIR}"
        CONFIGURE_COMMAND ""
        BUILD_COMMAND ""
        INSTALL_COMMAND ""
        LOG_DOWNLOAD ON
        UPDATE_COMMAND ""
        PATCH_COMMAND ""
        TLS_VERIFY ON
    )
    add_dependencies(external_downloads cgal_download)
endif()

# ========================================================================
# BOOST
# ========================================================================
if(NOT EXISTS "${BOOST_SOURCE_DIR}/boost/version.hpp")
    message(STATUS "Configuring Boost...")
    ExternalProject_Add(boost_download
        URL https://archives.boost.io/release/1.82.0/source/boost_1_82_0.tar.gz
        SOURCE_DIR "${BOOST_SOURCE_DIR}"
        CONFIGURE_COMMAND ""
        BUILD_COMMAND ""
        INSTALL_COMMAND ""
        LOG_DOWNLOAD
        ON
    )

    add_dependencies(external_downloads boost_download)
endif()

# ========================================================================
# EIGEN
# ========================================================================
if(NOT EXISTS "${EIGEN_SOURCE_DIR}/Eigen/Core")
    message(STATUS "Downloading Eigen...")
    ExternalProject_Add(
        eigen_download
        URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
        SOURCE_DIR "${EIGEN_SOURCE_DIR}"
        CONFIGURE_COMMAND ""
        BUILD_COMMAND ""
        INSTALL_COMMAND ""
        LOG_DOWNLOAD ON
        UPDATE_COMMAND ""
        PATCH_COMMAND ""
    )
    add_dependencies(external_downloads eigen_download)
endif()

# Add include directories
set(CGAL_INCLUDE_DIR "${CGAL_SOURCE_DIR}/include")
set(BOOST_INCLUDE_DIR "${BOOST_SOURCE_DIR}")
set(EIGEN_INCLUDE_DIR "${EIGEN_SOURCE_DIR}")

# Print include directories for verification
message(STATUS "====================================================")
message(STATUS "CGAL INCLUDE DIRECTORY: ${CGAL_INCLUDE_DIR}")
message(STATUS "BOOST INCLUDE DIRECTORY: ${BOOST_INCLUDE_DIR}")
message(STATUS "EIGEN INCLUDE DIRECTORY: ${EIGEN_INCLUDE_DIR}")
message(STATUS "====================================================")

include_directories(
    ${CGAL_INCLUDE_DIR}
    ${BOOST_INCLUDE_DIR}
    ${EIGEN_INCLUDE_DIR}
)

# Incase linking is not working check the includes
# add_compile_options(/showIncludes)

# Define libraries as header only
add_definitions(
    -DCGAL_HEADER_ONLY
    -DBOOST_ALL_NO_LIB
    -DBOOST_ALL_DYN_LINK=0
    -DCGAL_DISABLE_GMP
    -DCGAL_USE_BOOST_MP
)

# =====================================================================
# BOOST and CGAL flags to configure multiprecision
# =====================================================================
set(CGAL_DO_NOT_USE_MPZF ON CACHE BOOL "Do not use MPZF")
set(CGAL_USE_GMPXX OFF CACHE BOOL "Disable GMPXX")
set(CGAL_DISABLE_GMP ON CACHE BOOL "Disable GMP in CGAL")
set(CMAKE_DISABLE_FIND_PACKAGE_GMP ON CACHE BOOL "Disable CMake find package for GMP")
set(CMAKE_DISABLE_FIND_PACKAGE_MPFR ON CACHE BOOL "Disable CMake find package for MPFR")
set(CGAL_NT_USE_BOOST_MP ON CACHE BOOL "Use Boost Multiprecision")

# Eigen is header-only by default, no special defines needed

# =====================================================================
# Binding
# =====================================================================
if(NOT SKBUILD)
    message(WARNING "\
  This CMake file is meant to be executed using 'scikit-build'. Running
  it directly will almost certainly not produce the desired result. If
  you are a user trying to install this package, please use the command
  below, which will install all necessary build dependencies, compile
  the package in an isolated environment, and then install it.
  =====================================================================
   $ pip install .
  =====================================================================
  If you are a software developer, and this is your own package, then
  it is usually much more efficient to install the build dependencies
  in your environment once and use the following command that avoids
  a costly creation of a new virtual environment at every compilation:
  =====================================================================
   $ pip install nanobind scikit-build-core[pyproject]
   $ conda install cmake
   $ pip install --no-build-isolation -ve .
   $ pip install --no-build-isolation -ve . -Ceditable.rebuild=true
  =====================================================================
  You may optionally add -Ceditable.rebuild=true to auto-rebuild when
  the package is imported. Otherwise, you need to re-run the above
  after editing C++ files.")
endif()

# Try to import all Python components potentially needed by nanobind
find_package(Python 3.8
    REQUIRED COMPONENTS Interpreter Development.Module
    OPTIONAL_COMPONENTS Development.SABIModule)
# wheel.py-api=cp312 的候选必须真的链接 Limited API，不能静默退回普通 ABI。
if(SKBUILD AND Python_VERSION VERSION_GREATER_EQUAL "3.12" AND NOT TARGET Python::SABIModule)
    message(FATAL_ERROR "The cp312-abi3 wheel requires Python Development.SABIModule")
endif()

# Import nanobind through CMake's find_package mechanism
find_package(nanobind CONFIG REQUIRED)

# We are now ready to compile the actual extension module

# Automatically include all C++ source files from the main src directory
# Note: Any new source files must follow nanobind type conversion guidelines
# for proper Python/C++ type handling, especially for:
# - Eigen::Ref for matrix passing
# - std::tuple return types
# - numpy array handling (float64, int32)
# - row-major order enforcement
# See: https://github.com/wjakob/nanobind/tree/master/tests
#
# Important: If you add a new .cpp file, you must rebuild the project with:
# pip install --no-build-isolation -ve . -Ceditable.rebuild=true

# Enhanced PCH configuration
if (ENABLE_PRECOMPILED_HEADERS)
    set(CMAKE_PCH_INSTANTIATE_TEMPLATES ON)
    set(CMAKE_PCH_WARN_INVALID ON)
endif() 

# Function to add a nanobind module with include directories
function(add_nanobind_module module_name source_file)
    nanobind_add_module(${module_name} STABLE_ABI NB_STATIC ${source_file})

    target_include_directories(${module_name} PRIVATE
        ${CGAL_INCLUDE_DIR}
        ${BOOST_INCLUDE_DIR}
        ${EIGEN_INCLUDE_DIR}
    )

    add_dependencies(${module_name} external_downloads)

    if (ENABLE_PRECOMPILED_HEADERS)
        target_precompile_headers(${module_name} PRIVATE src/compas.h)
    endif()

    install(TARGETS ${module_name} LIBRARY DESTINATION compas_cgal)
endfunction()

# Add new modules here
add_nanobind_module(_types_std src/types_std.cpp)
add_nanobind_module(_booleans src/booleans.cpp)
add_nanobind_module(_meshing src/meshing.cpp)
add_nanobind_module(_intersections src/intersections.cpp)
add_nanobind_module(_measure src/measure.cpp)
add_nanobind_module(_reconstruction src/reconstruction.cpp)
add_nanobind_module(_planar_visibility src/planar_visibility.cpp)
add_nanobind_module(_polygon_partition src/polygon_partition.cpp)
add_nanobind_module(_segment_sweep src/segment_sweep.cpp)
add_nanobind_module(_snap_rounding src/snap_rounding.cpp)
add_nanobind_module(_minkowski_2 src/minkowski_2.cpp)
add_nanobind_module(_inscribed_areas src/inscribed_areas.cpp)
add_nanobind_module(_cone_graphs src/cone_graphs.cpp)
add_nanobind_module(_oriented_box src/oriented_box.cpp)
target_compile_definitions(_oriented_box PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_local_geometry_weights src/local_geometry_weights.cpp)
add_nanobind_module(_convex_distance src/convex_distance.cpp)
add_nanobind_module(_geometry_primitives src/geometry_primitives.cpp)
target_compile_definitions(_geometry_primitives PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_shape_detection src/shape_detection.cpp)
target_compile_definitions(_shape_detection PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_advanced_normals src/advanced_normals.cpp)
target_compile_definitions(_advanced_normals PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_pointset_processing src/pointset_processing.cpp)
target_compile_definitions(_pointset_processing PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_advancing_front src/advancing_front.cpp)
add_nanobind_module(_scale_space src/scale_space.cpp)
target_compile_definitions(_scale_space PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_skeletonization src/skeletonization.cpp)
target_compile_definitions(_skeletonization PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_slicer src/slicer.cpp)
add_nanobind_module(_straight_skeleton_2 src/straight_skeleton_2.cpp)
add_nanobind_module(_triangulation src/triangulation.cpp)
add_nanobind_module(_subdivision src/subdivision.cpp)
add_nanobind_module(_frechet_distance src/frechet_distance.cpp)
add_nanobind_module(_polylines src/polylines.cpp)
add_nanobind_module(_planar_polyline_simplification src/planar_polyline_simplification.cpp)

add_nanobind_module(_geodesics "src/geodesics.cpp;src/geodesics_exact.cpp")
add_nanobind_module(_isolines src/isolines.cpp)

add_nanobind_module(_repair src/repair.cpp)

add_nanobind_module(_alpha_wrap src/alpha_wrap.cpp)
add_nanobind_module(_aabb src/aabb.cpp)
add_nanobind_module(_soup_cleanup src/soup_cleanup.cpp)
add_nanobind_module(_periodic_delaunay_2 src/periodic_delaunay_2.cpp)
add_nanobind_module(_periodic_delaunay_3 src/periodic_delaunay_3.cpp)
add_nanobind_module(_spherical_triangulation src/spherical_triangulation.cpp)
add_nanobind_module(_point_geometry src/point_geometry.cpp)
add_nanobind_module(_alpha_shape_2 src/alpha_shape_2.cpp)
add_nanobind_module(_weighted_alpha_shape_2 src/weighted_alpha_shape_2.cpp)
add_nanobind_module(_alpha_shape_3 src/alpha_shape_3.cpp)
add_nanobind_module(_weighted_alpha_shape_3 src/weighted_alpha_shape_3.cpp)
add_nanobind_module(_point_search src/point_search.cpp)
add_nanobind_module(_interpolation_2 src/interpolation_2.cpp)
add_nanobind_module(_polygon_barycentric_2 src/polygon_barycentric_2.cpp)
add_nanobind_module(_planar_polygons "src/planar_polygons.cpp;src/planar_repair.cpp")
add_nanobind_module(_mesh_plane_clip src/mesh_plane_clip.cpp)
add_nanobind_module(_mesh_query_native src/mesh_query_native.cpp)
add_nanobind_module(_mesh_segmentation src/mesh_segmentation.cpp)
add_nanobind_module(_surface_uv "src/surface_uv.cpp;src/surface_uv_arap.cpp")
target_compile_definitions(_surface_uv PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_surface_simplification src/surface_simplification.cpp)
add_nanobind_module(_surface_deformation src/surface_deformation.cpp)
target_compile_definitions(_surface_deformation PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_grid_isosurface src/grid_isosurface.cpp)
add_nanobind_module(_surface_jet src/surface_jet.cpp)
target_compile_definitions(_surface_jet PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_surface_ridges src/surface_ridges.cpp)
add_nanobind_module(_tetrahedral_remeshing src/tetrahedral_remeshing.cpp)
add_nanobind_module(_apollonius_graph src/apollonius_graph.cpp)
add_nanobind_module(_volume_meshing "src/volume_meshing.cpp;src/volume_meshing_input.cpp")
# 单独限制重模板目标的编译资源；不改变其它模块。
if(MSVC)
    target_compile_options(_volume_meshing PRIVATE /bigobj)
else()
    target_compile_options(_volume_meshing PRIVATE -O1)
endif()
set_property(TARGET _volume_meshing PROPERTY INTERPROCEDURAL_OPTIMIZATION FALSE)
add_nanobind_module(_alpha_wrap_2 src/alpha_wrap_2.cpp)
add_nanobind_module(_segment_delaunay src/segment_delaunay.cpp)
add_nanobind_module(_box_intersection src/box_intersection.cpp)
add_nanobind_module(_barycentric_coordinates_3 src/barycentric_coordinates_3.cpp)
add_nanobind_module(_spatial_sorting src/spatial_sorting.cpp)
add_nanobind_module(_hyperbolic_triangulation src/hyperbolic_triangulation.cpp)
add_nanobind_module(_point_orthtree src/point_orthtree.cpp)
add_nanobind_module(_convex_decomposition_3 "src/convex_decomposition_3.cpp;src/convex_decomposition_checks.cpp")
add_nanobind_module(_skin_surface "src/skin_surface.cpp;src/skin_surface_validation.cpp")
if(MSVC)
    target_compile_options(_convex_decomposition_3 PRIVATE /bigobj)
    target_compile_options(_skin_surface PRIVATE /bigobj)
else()
    target_compile_options(_convex_decomposition_3 PRIVATE -O1)
    target_compile_options(_skin_surface PRIVATE -O1)
endif()
set_property(TARGET _convex_decomposition_3 _skin_surface PROPERTY INTERPROCEDURAL_OPTIMIZATION FALSE)
add_nanobind_module(_circular_intersections src/circular_intersections.cpp)
add_nanobind_module(_interval_index src/interval_index.cpp)
add_nanobind_module(_minkowski_sum_3 "src/minkowski_sum_3.cpp;src/convex_decomposition_checks.cpp")
if(MSVC)
    target_compile_options(_minkowski_sum_3 PRIVATE /bigobj)
else()
    target_compile_options(_minkowski_sum_3 PRIVATE -O1)
endif()
set_property(TARGET _minkowski_sum_3 PROPERTY INTERPROCEDURAL_OPTIMIZATION FALSE)
add_nanobind_module(_spherical_intersections src/spherical_intersections.cpp)
add_nanobind_module(_simplex_sampling src/simplex_sampling.cpp)
add_nanobind_module(_constrained_tetrahedralization "src/constrained_tetrahedralization.cpp;src/volume_meshing_input.cpp")
if(NOT MSVC)
    target_compile_options(_constrained_tetrahedralization PRIVATE -O1)
endif()
set_property(TARGET _constrained_tetrahedralization PROPERTY INTERPROCEDURAL_OPTIMIZATION FALSE)
add_nanobind_module(_planar_point_set src/planar_point_set.cpp)
add_nanobind_module(_streamline_tracing src/streamline_tracing.cpp)
add_nanobind_module(_shape_ransac src/shape_ransac.cpp)
add_nanobind_module(_delaunay_nd src/delaunay_nd.cpp)
target_compile_definitions(_delaunay_nd PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_periodic_volume_meshing src/periodic_volume_meshing.cpp)
target_compile_definitions(_periodic_volume_meshing PRIVATE CGAL_EIGEN3_ENABLED)
if(NOT MSVC)
    target_compile_options(_periodic_volume_meshing PRIVATE -O1)
endif()
set_property(TARGET _periodic_volume_meshing PROPERTY INTERPROCEDURAL_OPTIMIZATION FALSE)
add_nanobind_module(_box_index src/box_index.cpp)
add_nanobind_module(_voronoi_2 src/voronoi_2.cpp)
add_nanobind_module(_geometry_classification "src/geometry_classification.cpp;src/geometry_classification_features.cpp")
target_compile_definitions(_geometry_classification PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_transport_reconstruction_2 src/transport_reconstruction_2.cpp)
add_nanobind_module(_segment_envelope src/segment_envelope.cpp)
add_nanobind_module(_kernel_d_predicates src/kernel_d_predicates.cpp)
add_nanobind_module(_segment_delaunay_linf src/segment_delaunay_linf.cpp)
add_nanobind_module(_surface_cycle_topology src/surface_cycle_topology.cpp)
add_nanobind_module(_triangle_envelope src/triangle_envelope.cpp)
add_nanobind_module(_surface_approximation "src/surface_approximation.cpp;src/surface_approximation_checks.cpp")
target_compile_definitions(_surface_approximation PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_regularize_planes src/regularize_planes.cpp)
add_nanobind_module(_regularize_contours src/regularize_contours.cpp)
add_nanobind_module(_segment_arrangement src/segment_arrangement.cpp)
add_nanobind_module(_planar_mold_casting src/planar_mold_casting.cpp)
add_nanobind_module(_polygon_queries src/polygon_queries.cpp)
add_nanobind_module(_planar_nef src/planar_nef.cpp)
add_nanobind_module(_intrinsic_heat_geodesics src/intrinsic_heat_geodesics.cpp)
target_compile_definitions(_intrinsic_heat_geodesics PRIVATE CGAL_EIGEN3_ENABLED)
add_nanobind_module(_pointset_scales src/pointset_scales.cpp)
add_nanobind_module(_algebraic_roots src/algebraic_roots.cpp)
add_nanobind_module(_mesh_angle_smoothing src/mesh_angle_smoothing.cpp)
add_nanobind_module(_spatial_nef src/spatial_nef.cpp)
if(NOT MSVC)
    target_compile_options(_spatial_nef PRIVATE -O1)
endif()
set_property(TARGET _spatial_nef PROPERTY INTERPROCEDURAL_OPTIMIZATION FALSE)
add_nanobind_module(_hexahedral_complex src/hexahedral_complex.cpp)
add_nanobind_module(_labeled_volume_meshing src/labeled_volume_meshing.cpp)
if(NOT MSVC)
    target_compile_options(_labeled_volume_meshing PRIVATE -O1)
endif()
set_property(TARGET _labeled_volume_meshing PROPERTY INTERPROCEDURAL_OPTIMIZATION FALSE)
add_nanobind_module(_sorted_pair_sums src/sorted_pair_sums.cpp)
add_nanobind_module(_rounded_offsets_2 src/rounded_offsets_2.cpp)
add_nanobind_module(_periodic_regular_3 src/periodic_regular_3.cpp)
add_nanobind_module(_mesh_hole_filling "src/mesh_hole_filling.cpp;src/mesh_hole_filling_checks.cpp")
add_nanobind_module(_circular_arrangement src/circular_arrangement.cpp)
add_nanobind_module(_lattice_volumes src/lattice_volumes.cpp)
add_nanobind_module(_halfspace_projection src/halfspace_projection.cpp)
add_nanobind_module(_polygon_mesh_connectivity src/polygon_mesh_connectivity.cpp)
add_nanobind_module(_mesh_seams src/mesh_seams.cpp)
add_nanobind_module(_polynomial_algorithms src/polynomial_algorithms.cpp)
add_nanobind_module(_canonical_hyperplanes src/canonical_hyperplanes.cpp)
add_nanobind_module(_edge_threshold_components src/edge_threshold_components.cpp)
add_nanobind_module(_point_distance_bounds src/point_distance_bounds.cpp)
add_nanobind_module(_polygon_gluings src/polygon_gluings.cpp)
add_nanobind_module(_polyhedral_facet_split src/polyhedral_facet_split.cpp)
add_nanobind_module(_generalized_polygon_gluings src/generalized_polygon_gluings.cpp)
# GLPK 为独立构建选择：默认 wheel 和 CI 不引入该求解器。
option(SINDRE_CGAL_ENABLE_GLPK_RECONSTRUCTION "Enable opt-in GLPK polygonal reconstruction" OFF)
if(SINDRE_CGAL_ENABLE_GLPK_RECONSTRUCTION)
    set(SINDRE_CGAL_GLPK_INCLUDE_DIR "" CACHE PATH "Directory containing GLPK 5.0 glpk.h")
    set(SINDRE_CGAL_GLPK_STATIC_LIBRARY "" CACHE FILEPATH "Explicit native GLPK 5.0 static archive")
    if(NOT EXISTS "${SINDRE_CGAL_GLPK_INCLUDE_DIR}/glpk.h" OR
       NOT EXISTS "${SINDRE_CGAL_GLPK_STATIC_LIBRARY}" OR
       IS_DIRECTORY "${SINDRE_CGAL_GLPK_STATIC_LIBRARY}")
        message(FATAL_ERROR "Provide explicit GLPK 5.0 headers and static archive; automatic discovery is disabled")
    endif()
    if(MSVC)
        set(_glpk_archive_extension "lib")
    else()
        set(_glpk_archive_extension "a")
    endif()
    if(NOT SINDRE_CGAL_GLPK_STATIC_LIBRARY MATCHES "[.]${_glpk_archive_extension}$")
        message(FATAL_ERROR "GLPK must be a native static archive for this compiler")
    endif()
    add_library(sindre_cgal_glpk STATIC IMPORTED)
    set_target_properties(sindre_cgal_glpk PROPERTIES
        IMPORTED_LOCATION "${SINDRE_CGAL_GLPK_STATIC_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${SINDRE_CGAL_GLPK_INCLUDE_DIR}"
    )
    add_nanobind_module(_polygonal_reconstruction src/polygonal_reconstruction.cpp)
    target_link_libraries(_polygonal_reconstruction PRIVATE sindre_cgal_glpk)
    target_compile_definitions(_polygonal_reconstruction PRIVATE CGAL_USE_GLPK CGAL_EIGEN3_ENABLED)
    set_target_properties(_polygonal_reconstruction PROPERTIES INTERPROCEDURAL_OPTIMIZATION OFF)
    if(NOT MSVC)
        target_compile_options(_polygonal_reconstruction PRIVATE -O1)
    endif()
endif()
add_nanobind_module(_planar_edge_flip src/planar_edge_flip.cpp)
add_nanobind_module(_tetrahedral_complex src/tetrahedral_complex.cpp)
add_nanobind_module(_halfedge_face_join src/halfedge_face_join.cpp)
add_nanobind_module(_material_interfaces src/material_interfaces.cpp)
# CGAL 自带 CORE 用来精确求根；仅此模块启用，不引入 GMP/MPFR。
add_nanobind_module(_bolza_triangulation src/bolza_triangulation.cpp)
target_compile_definitions(_bolza_triangulation PRIVATE CGAL_USE_CORE=1)
if(MSVC)
    target_compile_options(_bolza_triangulation PRIVATE /bigobj)
endif()
add_nanobind_module(_furthest_delaunay_nd src/furthest_delaunay_nd.cpp)
if(MSVC)
    target_compile_options(_furthest_delaunay_nd PRIVATE /bigobj)
endif()
add_nanobind_module(_hyperbolic_surface src/hyperbolic_surface.cpp)
if(MSVC)
    target_compile_options(_hyperbolic_surface PRIVATE /bigobj)
endif()
add_nanobind_module(_convex_spherical_intersection src/convex_spherical_intersection.cpp)
if(MSVC)
    target_compile_options(_convex_spherical_intersection PRIVATE /bigobj)
endif()
# 已知上游崩溃输入只能通过隔离实验接口访问，默认不构建。
option(SINDRE_CGAL_ENABLE_EXPERIMENTAL_KINETIC_PARTITION "Enable isolated experimental kinetic partition" OFF)
if(SINDRE_CGAL_ENABLE_EXPERIMENTAL_KINETIC_PARTITION)
    add_nanobind_module(_kinetic_space_partition src/kinetic_space_partition.cpp)
    set(ksp_overlay "${CMAKE_CURRENT_BINARY_DIR}/ksp_guarded_include")
    set(ksp_header "${ksp_overlay}/CGAL/KSP_3/Data_structure.h")
    add_custom_target(ksp_guarded_header
        COMMAND "${CMAKE_COMMAND}"
            "-DINPUT=${CGAL_INCLUDE_DIR}/CGAL/KSP_3/Data_structure.h"
            "-DOUTPUT=${ksp_header}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ksp_guarded_header.cmake"
        BYPRODUCTS "${ksp_header}"
        VERBATIM
    )
    add_dependencies(ksp_guarded_header external_downloads)
    add_dependencies(_kinetic_space_partition ksp_guarded_header)
    target_include_directories(_kinetic_space_partition BEFORE PRIVATE "${ksp_overlay}")
    target_compile_definitions(_kinetic_space_partition PRIVATE CGAL_EIGEN3_ENABLED)
    if(NOT MSVC)
        target_compile_options(_kinetic_space_partition PRIVATE -O1)
    endif()
    set_property(TARGET _kinetic_space_partition PROPERTY INTERPROCEDURAL_OPTIMIZATION FALSE)
endif()
