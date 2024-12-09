cmake_minimum_required(VERSION 3.20)

set(CMAKE_CXX_COMPILER clang++)

project(evo
  VERSION 1.0
  DESCRIPTION "An evolutionary simulation framework"
  LANGUAGES CXX)

# Default to release build
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
endif()

set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Configurable architecture for compiler optimisations, useful for compiling
# on HPC clusters when the login nodes have a different architecture from the
# run nodes.
#
# For Cambridge HPC (https://docs.hpc.cam.ac.uk/hpc/user-guide/performance-tips.html):

# Partition        | Architecture keyword
# ---------------------------------------
# cclake           | cascadelake
# icelake          | icelake-server
# sapphire         | sapphirerapids
# amphere          | znver3
set(ARCH "native" CACHE STRING "Architecture to optimise for (-march)")

add_compile_options(
  "-gdwarf-4" "-Wall" "-Wpedantic" "-Wextra"
  "-march=${ARCH}" "-fno-math-errno" "-fno-trapping-math" "-DNDEBUG" "-g"
  "$<$<CONFIG:DEBUG>:-Og;-g2;-ggdb>"
)

option(STOCH "Build code with stochastic integration" OFF)
if(STOCH)
  add_compile_definitions(USE_STOCHASTIC_DIFF)
endif()

option(PIGMENT "Build code with pigments" OFF)
if(PIGMENT)
  add_compile_definitions(USE_PIGMENT)
endif()

option(MULTI_OBJECTIVE_AVG_SELECTION
  "Use average scalarised fitness for multiobjective phenotypes"
  OFF)
if(MULTI_OBJECTIVE_AVG_SELECTION)
  add_compile_definitions(MULTI_OBJECTIVE_AVG_SELECTION)
endif()

MESSAGE(STATUS "============= USER VARIABLES ===========")
MESSAGE(STATUS "Architecture type: " ${ARCH})
MESSAGE(STATUS "Build type: " ${CMAKE_BUILD_TYPE})
MESSAGE(STATUS "Stochastic integration: " ${STOCH})
MESSAGE(STATUS "Pigments: " ${PIGMENT})
MESSAGE(STATUS "Avg selection for multi objective: " ${MULTI_OBJECTIVE_AVG_SELECTION})
MESSAGE(STATUS "========================================")

# External libraries
# Logging library
include(FetchContent)
FetchContent_Declare(LoguruGitRepo
  GIT_REPOSITORY "https://github.com/emilk/loguru"
  GIT_TAG        "master"
)

set(LOGURU_WITH_STREAMS TRUE)
set(LOGURU_FILENAME_WIDTH 10)
set(LOGURU_STACKTRACES 0)
FetchContent_MakeAvailable(LoguruGitRepo)

# Main library
set(EVO_SRC_DIR "${PROJECT_SOURCE_DIR}/src/evo")
set(EVO_LIB_SOURCES
  "${EVO_SRC_DIR}/rng.cc"
  "${EVO_SRC_DIR}/serializer.cc"
  "${EVO_SRC_DIR}/thread_pool.cc"

  # Genotypes
  "${EVO_SRC_DIR}/genotypes/linear_genome.cc"

  # Phenotypes
  "${EVO_SRC_DIR}/phenotypes/morphology.cc"

  "${EVO_SRC_DIR}/phenotypes/petal.cc"
  "${EVO_SRC_DIR}/phenotypes/multitest.cc"
)
add_library(evo_lib ${EVO_LIB_SOURCES})
target_include_directories(evo_lib PRIVATE "${PROJECT_SOURCE_DIR}/include")
target_link_libraries(evo_lib PRIVATE loguru::loguru)
target_compile_definitions(
  evo_lib
  PUBLIC
  PROJECT_SOURCE_DIR=\"${PROJECT_SOURCE_DIR}\" # For loading databases
)
set_target_properties(evo_lib PROPERTIES UNITY_BUILD ON UNITY_BUILD_MODE BATCH)

# Main simulation executable
set(EVO_BIN_SRC_DIR "${PROJECT_SOURCE_DIR}/src/evo-bin")
add_executable(evo
  "${EVO_BIN_SRC_DIR}/main.cc"
  "${EVO_BIN_SRC_DIR}/cli.cc"
)
target_include_directories(evo PRIVATE "${PROJECT_SOURCE_DIR}/include")
target_link_libraries(evo PRIVATE evo_lib loguru::loguru)

# Analyse executable
set(EVO_ANALYSE_SRC_DIR "${PROJECT_SOURCE_DIR}/src/analyse-bin")
add_executable(analyse
  "${EVO_ANALYSE_SRC_DIR}/main.cc"
  "${EVO_ANALYSE_SRC_DIR}/cli.cc"
  "${EVO_ANALYSE_SRC_DIR}/prune.cc"
  "${EVO_ANALYSE_SRC_DIR}/develop.cc"
  "${EVO_ANALYSE_SRC_DIR}/jacobian.cc"
  "${EVO_ANALYSE_SRC_DIR}/mutation_neighbourhood.cc"
)
target_include_directories(analyse PRIVATE "${PROJECT_SOURCE_DIR}/include")
target_link_libraries(analyse PRIVATE evo_lib loguru::loguru)

# Tests
option(BUILD_TEST "Build the unit tests" OFF)

if("${CMAKE_BUILD_TYPE}" STREQUAL "Debug" OR BUILD_TEST)
  add_subdirectory(tests)
endif()
