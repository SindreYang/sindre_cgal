# 只为实验 KSP 目标生成固定版上游头文件的安全覆盖，不修改共享 CGAL。
file(SHA256 "${INPUT}" upstream_sha256)
if(NOT upstream_sha256 STREQUAL "06a345608db376d106418624bf98c6fddcf48eb54bc70fb8367dc673ae541890")
    message(FATAL_ERROR "The KSP guard applies only to the audited CGAL 6.2.1 Data_structure.h")
endif()
file(READ "${INPUT}" data)
string(REPLACE
    "#include <CGAL/license/Kinetic_space_partition.h>"
    "#include <CGAL/license/Kinetic_space_partition.h>\n#include <stdexcept>"
    data "${data}"
)
string(REPLACE
    "namespace internal {"
    [=[namespace internal {

class Invalid_partition_face : public std::runtime_error {
public:
  Invalid_partition_face()
    : std::runtime_error("CGAL KSP rejected an internal partition face; no geometry returned") {}
};

inline void require_valid_partition_face(bool invalid) {
  if (invalid)
    throw Invalid_partition_face();
}
]=]
    data "${data}"
)
set(previous [=[    if (fi == Support_plane::Mesh::null_face()) {
      std::cout << "ERROR: invalid face created!" << std::endl;
      for (std::size_t i = 0; i < f.vertices.size(); i++) {
        std::cout << "2 " << point_3(f.vertices[i]) << " " << point_3(f.vertices[(i + 1) % f.vertices.size()]) << std::endl;
      }
      std::cout << "ERROR: end of invalid face" << std::endl;
    }]=])
if(NOT data MATCHES "class Invalid_partition_face")
    message(FATAL_ERROR "Could not add the KSP typed failure")
endif()
string(FIND "${data}" "${previous}" previous_position)
if(previous_position LESS 0)
    message(FATAL_ERROR "Could not locate the exact verified KSP guard site")
endif()
string(REPLACE "${previous}"
    "    require_valid_partition_face(fi == Support_plane::Mesh::null_face());"
    data "${data}"
)
get_filename_component(out_dir "${OUTPUT}" DIRECTORY)
file(MAKE_DIRECTORY "${out_dir}")
file(WRITE "${OUTPUT}.tmp" "${data}")
execute_process(
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${OUTPUT}.tmp" "${OUTPUT}"
    RESULT_VARIABLE copy_status
)
if(NOT copy_status STREQUAL "0")
    message(FATAL_ERROR "Could not publish the target-local guarded KSP header: ${copy_status}")
endif()
file(REMOVE "${OUTPUT}.tmp")
