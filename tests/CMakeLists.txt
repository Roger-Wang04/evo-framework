set(CMAKE_CXX_COMPILER /usr/bin/c++)

include(FetchContent)
FetchContent_Declare(
  googletest
  URL https://github.com/google/googletest/archive/03597a01ee50ed33e9dfd640b249b4be3799d395.zip
)
# For Windows: Prevent overriding the parent project's compiler/linker settings
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

enable_testing()

add_definitions(-DPROJECT_SOURCE_DIR=\"${PROJECT_SOURCE_DIR}\")

add_executable(
  test
  linear_genome_test.cc
  grn_test.cc
  population_test.cc
  morphology_test.cc
  petal_test.cc
)
target_link_libraries(
  test
  GTest::gtest_main evo_lib loguru::loguru
)
target_include_directories(test PRIVATE "${PROJECT_SOURCE_DIR}/include" "${PROJECT_SOURCE_DIR}/tests")

include(GoogleTest)
gtest_discover_tests(test)
