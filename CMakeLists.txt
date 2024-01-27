cmake_minimum_required(VERSION 3.20)

project(evo
  VERSION 1.0
  DESCRIPTION "An evolutionary simulation framework"
  LANGUAGES CXX)

# set(CMAKE_CXX_FLAGS
#   "-g -Wall -O3 -march=native -mavx2 -mmmx -msse -msse2
# 	 -DDSFMT_MEXP=521 -DHAVE_SSE2 -DNDEBUG
# 	 -fno-trapping-math -fno-signed-zeros -fveclib=libmvec -gdwarf-4")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Logging library
set(CMAKE_CXX_COMPILER /usr/bin/c++)
include(FetchContent)
FetchContent_Declare(LoguruGitRepo
    GIT_REPOSITORY "https://github.com/emilk/loguru"
    GIT_TAG        "master"
)

set(LOGURU_WITH_STREAMS TRUE)
FetchContent_MakeAvailable(LoguruGitRepo)

set(CMAKE_CXX_COMPILER clang++)

# Main library
set(EVO_SRC_DIR "${PROJECT_SOURCE_DIR}/src/evo")
set(EVO_LIB_SOURCES
  "${EVO_SRC_DIR}/rng.cc"

  # Genotypes
  "${EVO_SRC_DIR}/genotypes/linear_genome.cc"
  "${EVO_SRC_DIR}/genotypes/grn.cc"

  # Phenotypes
  "${EVO_SRC_DIR}/phenotypes/cell_1d.cc"
)
add_library(evo_lib ${EVO_LIB_SOURCES})
target_include_directories(evo_lib PRIVATE "${PROJECT_SOURCE_DIR}/include")

# Main executable
add_executable(evo "${EVO_SRC_DIR}/main.cc")
target_include_directories(evo PRIVATE "${PROJECT_SOURCE_DIR}/include")
target_link_libraries(evo PRIVATE evo_lib loguru::loguru)

add_subdirectory(tests)
