cmake_minimum_required(VERSION 3.21)
project(us-ca-powergrid-ml LANGUAGES C CXX ASM)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(PG_BUILD_TESTS "Build tests" ON)
option(PG_BUILD_BENCH "Build benchmarks" ON)
set(PGM_BUILD_TESTS ${PG_BUILD_TESTS} CACHE BOOL "" FORCE)
set(PGM_BUILD_BENCH ${PG_BUILD_BENCH} CACHE BOOL "" FORCE)
if(PG_BUILD_TESTS)
  enable_testing()
endif()

add_subdirectory(libs/pg-math)
