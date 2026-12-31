cmake_minimum_required(VERSION 3.20)
project(rlife LANGUAGES CXX)

find_package(OpenMP REQUIRED)

add_library(rlife_indexed_executor STATIC src/rlife/indexed_executor.cpp)
target_compile_features(rlife_indexed_executor PRIVATE cxx_std_20)
target_compile_options(rlife_indexed_executor PRIVATE -Wall -Wextra -Wpedantic)
target_link_libraries(rlife_indexed_executor PRIVATE OpenMP::OpenMP_CXX)

add_executable(rlife src/main.cpp src/rlife/partition.cpp src/rlife/boundary_search.cpp src/rlife/terminal_search.cpp src/rlife/row_search.cpp src/rlife/frontier.cpp src/rlife/lattice_cycle.cpp)
target_include_directories(rlife PRIVATE src)
target_compile_features(rlife PRIVATE cxx_std_20)
target_compile_options(rlife PRIVATE -Wall -Wextra -Wpedantic)
target_link_libraries(rlife PRIVATE rlife_indexed_executor)

option(RLIFE_ZSTD "Support independently compressed frontier blocks" OFF)
if(RLIFE_ZSTD)
  find_library(RLIFE_ZSTD_LIBRARY NAMES zstd libzstd.so.1 REQUIRED)
  target_compile_definitions(rlife PRIVATE RLIFE_ZSTD)
  target_link_libraries(rlife PRIVATE ${RLIFE_ZSTD_LIBRARY})
endif()

option(RLIFE_NATIVE "Optimize for the build host CPU" ON)
if(RLIFE_NATIVE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(arm64|aarch64|ARM64)$")
    set(RLIFE_NATIVE_FLAG -mcpu=native)
  else()
    set(RLIFE_NATIVE_FLAG -march=native)
  endif()
  target_compile_options(rlife PRIVATE ${RLIFE_NATIVE_FLAG})
  target_compile_options(rlife_indexed_executor PRIVATE ${RLIFE_NATIVE_FLAG})
endif()

include(CTest)
if(BUILD_TESTING)
  add_executable(structural_regression tests/structural_regression.cpp)
  target_include_directories(structural_regression PRIVATE src)
  target_compile_features(structural_regression PRIVATE cxx_std_20)
  target_compile_options(structural_regression PRIVATE -Wall -Wextra -Wpedantic)
  target_link_libraries(structural_regression PRIVATE rlife_indexed_executor)
  if(RLIFE_NATIVE_FLAG)
    target_compile_options(structural_regression PRIVATE ${RLIFE_NATIVE_FLAG})
  endif()
  add_test(NAME structural_regression COMMAND structural_regression)
  add_executable(boundary_regression tests/boundary_regression.cpp)
  target_include_directories(boundary_regression PRIVATE src)
  target_compile_features(boundary_regression PRIVATE cxx_std_20)
  target_compile_options(boundary_regression PRIVATE -Wall -Wextra -Wpedantic)
  target_link_libraries(boundary_regression PRIVATE rlife_indexed_executor)
  if(RLIFE_NATIVE_FLAG)
    target_compile_options(boundary_regression PRIVATE ${RLIFE_NATIVE_FLAG})
  endif()
  add_test(NAME boundary_regression COMMAND boundary_regression)
  add_executable(lattice_regression tests/lattice_regression.cpp)
  target_include_directories(lattice_regression PRIVATE src)
  target_compile_features(lattice_regression PRIVATE cxx_std_20)
  target_compile_options(lattice_regression PRIVATE -Wall -Wextra -Wpedantic)
  if(RLIFE_NATIVE_FLAG)
    target_compile_options(lattice_regression PRIVATE ${RLIFE_NATIVE_FLAG})
  endif()
  add_test(NAME lattice_regression COMMAND lattice_regression)
  add_executable(frontier_projection tests/frontier_projection.cpp)
  target_include_directories(frontier_projection PRIVATE src)
  target_compile_features(frontier_projection PRIVATE cxx_std_20)
  target_compile_options(frontier_projection PRIVATE -Wall -Wextra -Wpedantic)
  if(RLIFE_NATIVE_FLAG)
    target_compile_options(frontier_projection PRIVATE ${RLIFE_NATIVE_FLAG})
  endif()
  add_test(NAME frontier_projection COMMAND frontier_projection)
  add_test(
    NAME lattice_rows
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/lattice_rows.py $<TARGET_FILE:rlife>
  )
  add_test(
    NAME boundary_search
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/boundary_search.py $<TARGET_FILE:rlife>
  )
  add_test(
    NAME adaptive_checkpoint
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/adaptive_checkpoint.py $<TARGET_FILE:rlife>
  )
  add_test(
    NAME frontier
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/frontier.py $<TARGET_FILE:rlife>
            $<$<BOOL:${RLIFE_ZSTD}>:--zstd>
  )
  add_test(
    NAME frontier_live
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/frontier_live.py $<TARGET_FILE:rlife>
            $<$<BOOL:${RLIFE_ZSTD}>:--zstd>
  )
  add_test(
    NAME search_regression_full
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/search_regression.sh $<TARGET_FILE:rlife> full
  )
  add_test(
    NAME search_smoke
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/search_regression.sh $<TARGET_FILE:rlife> smoke
  )
  set_tests_properties(search_regression_full PROPERTIES TIMEOUT 300 LABELS "full;regression")
  set_tests_properties(search_smoke PROPERTIES TIMEOUT 60 LABELS "smoke;regression")
  set_tests_properties(structural_regression boundary_regression lattice_regression lattice_rows boundary_search adaptive_checkpoint frontier frontier_projection frontier_live
                       PROPERTIES TIMEOUT 120 LABELS "regression")
endif()
