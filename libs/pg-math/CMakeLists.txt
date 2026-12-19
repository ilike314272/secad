cmake_minimum_required(VERSION 3.21)
project(pg-math VERSION 0.1.0 LANGUAGES C CXX ASM)

option(PGM_BUILD_TESTS "Build the pg-math tests" ${PROJECT_IS_TOP_LEVEL})
option(PGM_BUILD_BENCH "Build the pg-math benchmark" ${PROJECT_IS_TOP_LEVEL})
option(PGM_USE_ASM "Use the assembly kernels" ON)

if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU" OR CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  message(FATAL_ERROR "pg-math needs clang/clang++ or gcc/g++. On Windows configure with "
                      "-DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ (not cl or clang-cl).")
endif()
if(NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^(AMD64|x86_64|amd64)$")
  message(FATAL_ERROR "pg-math targets x86-64 only")
endif()

# Scheduling hints only; the instruction sets are fixed by the -m flags so one binary runs everywhere.
include(CheckCXXCompilerFlag)
foreach(cpu alderlake znver5 znver4)
  check_cxx_compiler_flag(-mtune=${cpu} PGM_HAVE_TUNE_${cpu})
endforeach()
set(avx2_flags -mavx2 -mfma -mbmi -mbmi2 -mpopcnt)
set(avx512_flags ${avx2_flags} -mavx512f -mavx512dq -mavx512bw -mavx512vl -mavx512vpopcntdq -mprefer-vector-width=512)
if(PGM_HAVE_TUNE_alderlake)
  list(APPEND avx2_flags -mtune=alderlake)
endif()
if(PGM_HAVE_TUNE_znver5)
  list(APPEND avx512_flags -mtune=znver5)
elseif(PGM_HAVE_TUNE_znver4)
  list(APPEND avx512_flags -mtune=znver4)
endif()

function(pgm_add_library name avx512_source)
  add_library(${name} STATIC src/dispatch.cpp src/isa_scalar.cpp src/isa_avx2.cpp ${avx512_source}
                             src/linalg.c src/ode.c src/util.c)
  target_include_directories(${name} PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include> $<INSTALL_INTERFACE:include>
                                     PRIVATE src)
  target_compile_features(${name} PUBLIC c_std_11 PRIVATE cxx_std_17)
  set_target_properties(${name} PROPERTIES POSITION_INDEPENDENT_CODE ON)
  # No contraction: results must not depend on which FMAs a compiler chooses to form.
  target_compile_options(${name} PRIVATE $<$<COMPILE_LANGUAGE:C,CXX>:-Wall -Wextra -ffp-contract=off -fno-math-errno>
                                         $<$<COMPILE_LANGUAGE:CXX>:-fno-exceptions -fno-rtti -Wno-unused-function>)
  if(PGM_USE_ASM)
    target_sources(${name} PRIVATE src/gemm_x86.S src/lanes_x86.S)
    # CMake does not see what assembly files include.
    set_source_files_properties(src/gemm_x86.S PROPERTIES OBJECT_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/gemm_tile.inc)
    set_source_files_properties(src/lanes_x86.S PROPERTIES OBJECT_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/lanes.inc)
    target_compile_definitions(${name} PRIVATE PGM_USE_ASM)
  endif()
  if(UNIX)
    target_link_libraries(${name} PUBLIC m)
  endif()
endfunction()
set_source_files_properties(src/isa_avx2.cpp tests/isa_avx512_emulated.cpp PROPERTIES COMPILE_OPTIONS "${avx2_flags}")
set_source_files_properties(src/isa_avx512.cpp PROPERTIES COMPILE_OPTIONS "${avx512_flags}")

pgm_add_library(pg_math src/isa_avx512.cpp)
add_library(pg::math ALIAS pg_math)

if(PGM_BUILD_TESTS)
  enable_testing()
  add_executable(pgm_test tests/test_pgmath.cpp)
  target_link_libraries(pgm_test PRIVATE pg_math)
  target_include_directories(pgm_test PRIVATE src)
  target_compile_features(pgm_test PRIVATE cxx_std_17)
  add_test(NAME pgmath COMMAND pgm_test)

  # The AVX-512 assembly in an interpreter, against the AVX2 form.
  find_package(Python3 3.13 COMPONENTS Interpreter QUIET)
  if(PGM_USE_ASM AND Python3_Interpreter_FOUND AND CMAKE_C_COMPILER_ID MATCHES "Clang")
    add_test(NAME pgmath_avx512_assembly COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_avx512_asm.py)
  endif()

  # The AVX-512 source with its intrinsics replaced by plain C, so its logic is tested on any CPU.
  pgm_add_library(pg_math_emulated tests/isa_avx512_emulated.cpp)
  target_compile_definitions(pg_math_emulated PRIVATE PGM_EMULATE_AVX512)
  add_executable(pgm_test_emulated tests/test_pgmath.cpp)
  target_link_libraries(pgm_test_emulated PRIVATE pg_math_emulated)
  target_include_directories(pgm_test_emulated PRIVATE src)
  target_compile_features(pgm_test_emulated PRIVATE cxx_std_17)
  target_compile_definitions(pgm_test_emulated PRIVATE PGM_EMULATE_AVX512)
  add_test(NAME pgmath_avx512_emulated COMMAND pgm_test_emulated)
endif()

if(PGM_BUILD_BENCH)
  add_executable(pgm_bench bench/bench_pgmath.cpp)
  target_link_libraries(pgm_bench PRIVATE pg_math)
  target_include_directories(pgm_bench PRIVATE src)
  target_compile_features(pgm_bench PRIVATE cxx_std_17)
endif()

include(GNUInstallDirs)
install(TARGETS pg_math EXPORT pg-math ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
set_target_properties(pg_math PROPERTIES EXPORT_NAME math)
install(EXPORT pg-math NAMESPACE pg:: FILE pg-math-config.cmake DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pg-math)
