# CGAL 6.2.1 快捷效应估计硬编码 10% 样本，类别不足 10 点时除以零。
# 关闭其头文件内宏，使用上游已有的完整样本分支。依赖和许可保持原样。
file(SHA256 "${INPUT}" digest)
if(NOT digest STREQUAL "a13dcd2daf115fe6fabcd184354395a54fbeaf00f0880cbf9ced3a93063af9d7")
    message(FATAL_ERROR "Unexpected CGAL weighted classifier header; recheck training sampling before building")
endif()
file(READ "${INPUT}" source)
string(REPLACE "#define CLASSIFICATION_TRAINING_QUICK_ESTIMATION"
               "// Modified by sindre-cgal on 2026-12-17: use CGAL's full-sample training branch."
               patched "${source}")
if(EXISTS "${OUTPUT}")
    file(READ "${OUTPUT}" current)
    if("${current}" STREQUAL "${patched}")
        return()
    endif()
endif()
file(WRITE "${OUTPUT}" "${patched}")
