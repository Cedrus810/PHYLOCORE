cmake_minimum_required(VERSION 3.20)
project(phylocore VERSION 0.2.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(PHYLOCORE_BUILD_TESTS "Build PHYLOCORE tests" ON)
option(PHYLOCORE_STATIC_LINK "Link the PHYLOCORE CLI as a static executable" ON)
option(PHYLOCORE_BUILD_BENCHMARKS "Build PHYLOCORE benchmarks" OFF)
option(PHYLOCORE_BUILD_EXAMPLES "Build PHYLOCORE examples" ON)

set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build shared libraries" FORCE)

configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/include/phylocore/version.hpp.in
  ${CMAKE_CURRENT_BINARY_DIR}/generated/phylocore/version.hpp
  @ONLY
)

add_library(phylocore_core
  src/types.cpp
  src/io.cpp
  src/patterns.cpp
  src/distance.cpp
  src/protein_models.cpp
  src/protein_distance.cpp
  src/tree.cpp
  src/operators.cpp
  src/optimize.cpp
  src/search.cpp
  src/spr.cpp
  src/ensemble.cpp
  src/metrics.cpp
)
add_library(phylocore::core ALIAS phylocore_core)
target_include_directories(phylocore_core PUBLIC
  ${CMAKE_CURRENT_BINARY_DIR}/generated
  ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_compile_options(phylocore_core PRIVATE -Wall -Wextra -Wpedantic)

add_executable(phylocore src/main.cpp)
target_link_libraries(phylocore PRIVATE phylocore::core)
target_compile_options(phylocore PRIVATE -Wall -Wextra -Wpedantic)
if(PHYLOCORE_STATIC_LINK)
  target_link_options(phylocore PRIVATE -static -s)
endif()

install(TARGETS phylocore_core phylocore
  ARCHIVE DESTINATION lib
  RUNTIME DESTINATION bin
)
install(DIRECTORY include/phylocore/ DESTINATION include/phylocore
  FILES_MATCHING PATTERN "*.hpp"
)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/generated/phylocore/version.hpp
  DESTINATION include/phylocore
)
install(FILES README.md LICENSE docs/API.md docs/RELEASE_NOTES.md
  DESTINATION share/doc/phylocore
)
install(DIRECTORY packaging/baseline/ DESTINATION share/phylocore/baseline)

add_custom_target(release
  COMMAND ${CMAKE_COMMAND}
    -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
    -DBUILD_DIR=${CMAKE_BINARY_DIR}
    -DBINARY=$<TARGET_FILE:phylocore>
    -DVERSION=${PROJECT_VERSION}
    -DSYSTEM_NAME=${CMAKE_SYSTEM_NAME}
    -DSYSTEM_PROCESSOR=${CMAKE_SYSTEM_PROCESSOR}
    -DBUILD_CONFIG=$<CONFIG>
    -DSTATIC_LINK=${PHYLOCORE_STATIC_LINK}
    -P ${CMAKE_SOURCE_DIR}/cmake/Release.cmake
  DEPENDS phylocore
  COMMENT "Building versioned static PHYLOCORE release package"
  VERBATIM
)

if(PHYLOCORE_BUILD_TESTS)
  enable_testing()
  add_executable(phylocore_tests
    tests/core_tests.cpp
    tests/types_tests.cpp
    tests/io_tests.cpp
    tests/distance_tests.cpp
    tests/operators_tests.cpp
    tests/fit_tests.cpp
    tests/search_tests.cpp
    tests/tree_tests.cpp
    tests/metrics_tests.cpp
    tests/ensemble_tests.cpp
    tests/property_tests.cpp
  )
  target_link_libraries(phylocore_tests PRIVATE phylocore::core)
  target_compile_options(phylocore_tests PRIVATE -Wall -Wextra -Wpedantic)
  add_test(NAME core_tests COMMAND phylocore_tests)
  add_test(NAME cli_smoke
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli_smoke.sh $<TARGET_FILE:phylocore>)
  add_executable(phylocore_differential tests/upstream_regression/compare_core.cpp)
  target_link_libraries(phylocore_differential PRIVATE phylocore::core)
  target_compile_options(phylocore_differential PRIVATE -Wall -Wextra -Wpedantic)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/upstream/exe/dnadist)
    add_test(NAME phylip_differential
      COMMAND phylocore_differential $<TARGET_FILE:phylocore>
              ${CMAKE_CURRENT_SOURCE_DIR}/upstream/exe)
  endif()
endif()

if(PHYLOCORE_BUILD_BENCHMARKS)
  add_executable(phylocore_benchmark benchmarks/benchmark_core.cpp)
  target_link_libraries(phylocore_benchmark PRIVATE phylocore::core)
  target_compile_options(phylocore_benchmark PRIVATE -Wall -Wextra -Wpedantic)
  target_compile_definitions(phylocore_benchmark PRIVATE
    PHYLOCORE_BENCHMARK_BUILD_TYPE="$<CONFIG>"
    PHYLOCORE_BENCHMARK_SYSTEM_PROCESSOR="${CMAKE_SYSTEM_PROCESSOR}"
  )
  if(PHYLOCORE_BUILD_TESTS)
    add_test(NAME benchmark_smoke
      COMMAND phylocore_benchmark --quick --repeats 1
              --output ${CMAKE_CURRENT_BINARY_DIR}/benchmark-smoke.json
              --csv ${CMAKE_CURRENT_BINARY_DIR}/benchmark-smoke.csv)
  endif()
endif()

if(PHYLOCORE_BUILD_EXAMPLES)
  add_executable(phylocore_example_minimal examples/minimal.cpp)
  target_link_libraries(phylocore_example_minimal PRIVATE phylocore::core)
  target_compile_options(phylocore_example_minimal PRIVATE -Wall -Wextra -Wpedantic)
  if(PHYLOCORE_BUILD_TESTS)
    add_test(NAME example_smoke COMMAND phylocore_example_minimal)
  endif()
endif()
