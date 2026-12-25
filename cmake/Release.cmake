if(NOT DEFINED SOURCE_DIR OR NOT DEFINED BUILD_DIR OR NOT DEFINED BINARY)
  message(FATAL_ERROR "SOURCE_DIR, BUILD_DIR, and BINARY are required")
endif()

if(NOT DEFINED VERSION)
  set(VERSION "0.0.0")
endif()
if(NOT DEFINED SYSTEM_NAME)
  set(SYSTEM_NAME "unknown")
endif()
if(NOT DEFINED SYSTEM_PROCESSOR)
  set(SYSTEM_PROCESSOR "unknown")
endif()
if(NOT DEFINED BUILD_CONFIG)
  set(BUILD_CONFIG "Release")
endif()

if(DEFINED STATIC_LINK AND NOT STATIC_LINK)
  message(FATAL_ERROR "The release target requires PHYLOCORE_STATIC_LINK=ON")
endif()
if(NOT BUILD_CONFIG MATCHES "^(Release|RelWithDebInfo)$")
  message(FATAL_ERROR "The release target requires a Release or RelWithDebInfo build")
endif()

string(TOLOWER "${SYSTEM_NAME}-${SYSTEM_PROCESSOR}" platform)
set(package_name "phylocore-${VERSION}-${platform}")
set(release_dir "${BUILD_DIR}/dist")
set(stage_dir "${release_dir}/${package_name}")
set(archive_path "${release_dir}/${package_name}.tar.gz")

file(REMOVE_RECURSE "${stage_dir}")
file(REMOVE "${archive_path}" "${archive_path}.sha256")
file(MAKE_DIRECTORY "${stage_dir}/bin" "${stage_dir}/share/phylocore/baseline")

file(COPY "${BINARY}" DESTINATION "${stage_dir}/bin"
  FILE_PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE
                   GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
file(COPY "${SOURCE_DIR}/README.md" "${SOURCE_DIR}/LICENSE"
      "${SOURCE_DIR}/docs/API.md" "${SOURCE_DIR}/docs/RELEASE_NOTES.md"
     DESTINATION "${stage_dir}")
file(COPY "${SOURCE_DIR}/packaging/install.sh"
          "${SOURCE_DIR}/packaging/uninstall.sh"
          "${SOURCE_DIR}/packaging/verify.sh"
     DESTINATION "${stage_dir}"
  FILE_PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE
                   GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
file(COPY "${SOURCE_DIR}/packaging/baseline/"
     DESTINATION "${stage_dir}/share/phylocore/baseline")

file(WRITE "${stage_dir}/RELEASE_INFO.txt"
  "PHYLOCORE_VERSION=${VERSION}\n"
  "BUILD_SYSTEM=${SYSTEM_NAME}\n"
  "BUILD_PROCESSOR=${SYSTEM_PROCESSOR}\n"
  "BUILD_CONFIG=${BUILD_CONFIG}\n"
  "LINKAGE=static\n")

file(GLOB_RECURSE package_files LIST_DIRECTORIES false RELATIVE "${stage_dir}" "${stage_dir}/*")
execute_process(
  COMMAND "${CMAKE_COMMAND}" -E sha256sum ${package_files}
  WORKING_DIRECTORY "${stage_dir}"
  RESULT_VARIABLE checksum_result
  OUTPUT_FILE "${stage_dir}/SHA256SUMS"
)
if(NOT checksum_result EQUAL 0)
  message(FATAL_ERROR "Failed to generate SHA256SUMS")
endif()

execute_process(
  COMMAND "${CMAKE_COMMAND}" -E tar czf "${archive_path}" "${package_name}"
  WORKING_DIRECTORY "${release_dir}"
  RESULT_VARIABLE archive_result
)
if(NOT archive_result EQUAL 0)
  message(FATAL_ERROR "Failed to create release archive")
endif()

execute_process(
  COMMAND "${CMAKE_COMMAND}" -E sha256sum "${package_name}.tar.gz"
  WORKING_DIRECTORY "${release_dir}"
  RESULT_VARIABLE archive_checksum_result
  OUTPUT_FILE "${archive_path}.sha256"
)
if(NOT archive_checksum_result EQUAL 0)
  message(FATAL_ERROR "Failed to generate archive checksum")
endif()

message(STATUS "Release archive: ${archive_path}")
message(STATUS "SHA256 file:    ${archive_path}.sha256")
