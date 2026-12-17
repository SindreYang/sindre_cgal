# CGAL 6.2.1 的普通球面叠置遇孤立点时跳过 check_sphere。
# 对该实例补齐双半球选择，保持原生扫掠、布尔运算和合法单半球优化。
file(SHA256 "${INPUT}" digest)
if(NOT digest STREQUAL "68a8ad48406013fa959a3fd3b30a145cd3696a2d330710f4a32311ff42cbcae0")
    message(FATAL_ERROR "Unexpected CGAL spherical overlayer header; recheck isolated-point sweep")
endif()
file(READ "${INPUT}" source)
string(REPLACE "  bool compute_halfsphere[3][2];"
               "  bool compute_halfsphere[3][2]{};" patched "${source}")
set(before [=[
  if(cs != -1)
    cs = check_sphere(L, compute_halfsphere);
#endif]=])
set(after [=[
  if(cs != -1)
    cs = check_sphere(L, compute_halfsphere);
  else {
    // Modified by sindre-cgal on 2026-12-17: mirror the association overload.
    compute_halfsphere[2][0] = true;
    compute_halfsphere[2][1] = true;
  }
#endif]=])
string(REPLACE "${before}" "${after}" patched "${patched}")
if(EXISTS "${OUTPUT}")
    file(READ "${OUTPUT}" current)
    if("${current}" STREQUAL "${patched}")
        return()
    endif()
endif()
file(WRITE "${OUTPUT}" "${patched}")
