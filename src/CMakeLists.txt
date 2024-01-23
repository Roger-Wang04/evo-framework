set(SOURCES main.cpp linear_genome.cpp rng.cpp)

add_executable(evo ${SOURCES})

target_include_directories(evo PRIVATE "${PROJECT_SOURCE_DIR}/include/evo")
