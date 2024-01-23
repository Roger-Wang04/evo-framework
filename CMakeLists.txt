cmake_minimum_required(VERSION 3.20)

project(evo
  VERSION 1.0
  DESCRIPTION "An evolutionary simulation framework"
  LANGUAGES CXX)

set(CMAKE_CXX_COMPILER clang++)
# set(CMAKE_CXX_FLAGS
#   "-g -Wall -O3 -march=native -mavx2 -mmmx -msse -msse2
# 	 -DDSFMT_MEXP=521 -DHAVE_SSE2 -DNDEBUG
# 	 -fno-trapping-math -fno-signed-zeros -fveclib=libmvec -gdwarf-4")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_subdirectory(src)
