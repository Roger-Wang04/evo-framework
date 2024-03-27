set(CMAKE_CXX_COMPILER /usr/bin/c++)

cmake_policy(VERSION 3.14...3.25)

include(FetchContent)
FetchContent_Declare(
  googletest
  URL https://github.com/google/googletest/archive/03597a01ee50ed33e9dfd640b249b4be3799d395.zip
)
# For Windows: Prevent overriding the parent project's compiler/linker settings
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

enable_testing()

add_library(evo_lib_test ${EVO_LIB_SOURCES})
target_include_directories(evo_lib_test PRIVATE "${PROJECT_SOURCE_DIR}/include")
target_link_libraries(evo_lib_test PRIVATE loguru::loguru)
set_target_properties(evo_lib_test PROPERTIES UNITY_BUILD ON UNITY_BUILD_MODE BATCH)

target_compile_definitions(
  evo_lib_test
  PUBLIC
  USE_DIMERS # So we can run test cases which uses dimer code
  USE_HOUSEKEEPING_GENE
  DO_NOT_KEEP_ONE_OF_EACH_GENE
)

target_compile_definitions(
  evo_lib_test
  PUBLIC
  PROJECT_SOURCE_DIR=\"${PROJECT_SOURCE_DIR}\" # For loading databases
)

add_executable(
  test
  linear_genome_test.cc
  grn_test.cc
  population_test.cc
  morphology_test.cc
  petal_test.cc
  math_test.cc
)

target_link_libraries(
  test
  GTest::gtest_main evo_lib_test loguru::loguru
)

target_include_directories(test
  PRIVATE
  "${PROJECT_SOURCE_DIR}/include" "${PROJECT_SOURCE_DIR}/tests")

include(GoogleTest)
gtest_discover_tests(test)
