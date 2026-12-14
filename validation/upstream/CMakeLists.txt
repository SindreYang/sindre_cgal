cmake_minimum_required(VERSION 3.26)
project(sindre_cgal_upstream_parity LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(PARITY_DEPS_DIR "" CACHE PATH "Bootstrap source root")
foreach(check IN ITEMS CGAL-6.2.1/include/CGAL/version.h boost_1_82_0/boost/version.hpp eigen-3.4.0/Eigen/Core)
    if(NOT EXISTS "${PARITY_DEPS_DIR}/${check}")
        message(FATAL_ERROR "Missing pinned dependency: ${check}; run prepare.py first")
    endif()
endforeach()

find_package(Threads REQUIRED)
add_library(parity_headers INTERFACE)
target_include_directories(parity_headers SYSTEM INTERFACE
    "${PARITY_DEPS_DIR}/CGAL-6.2.1/include"
    "${PARITY_DEPS_DIR}/boost_1_82_0"
    "${PARITY_DEPS_DIR}/eigen-3.4.0"
)
target_compile_definitions(parity_headers INTERFACE
    CGAL_HEADER_ONLY CGAL_DISABLE_GMP CGAL_USE_BOOST_MP BOOST_ALL_NO_LIB BOOST_ALL_DYN_LINK=0
)
target_link_libraries(parity_headers INTERFACE Threads::Threads)
# 与绑定使用相同舍入模式；预言机只比较结果，不测性能，低优化可降低模板编译内存。
if(MSVC)
    target_compile_options(parity_headers INTERFACE /bigobj /Zm1200 /fp:strict)
else()
    target_compile_options(parity_headers INTERFACE -frounding-math -g0)
endif()

foreach(algorithm IN ITEMS boolean repair clipping volume mesh3 segmentation)
    add_executable(${algorithm}_oracle "cpp/${algorithm}_oracle.cpp")
    target_link_libraries(${algorithm}_oracle PRIVATE parity_headers)
    # 保留 CGAL 的浮点语义；仅大型 snap-rounding 参考程序需要轻量优化。
    if(algorithm STREQUAL "repair")
        target_compile_options(${algorithm}_oracle PRIVATE "$<IF:$<CXX_COMPILER_ID:MSVC>,/O1,-O1>")
    else()
        target_compile_options(${algorithm}_oracle PRIVATE "$<IF:$<CXX_COMPILER_ID:MSVC>,/Od,-O0>")
    endif()
    set_target_properties(${algorithm}_oracle PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
        RUNTIME_OUTPUT_DIRECTORY_RELEASE "${CMAKE_BINARY_DIR}/bin"
    )
endforeach()
