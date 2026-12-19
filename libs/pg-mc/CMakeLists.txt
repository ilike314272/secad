# pg-mc: Monte Carlo engine, built as a shared library so that Python can load it.
find_package(Threads REQUIRED)

add_library(pg_mc SHARED src/engine.cpp)
add_library(pg::mc ALIAS pg_mc)
target_include_directories(pg_mc PUBLIC include PRIVATE src)
target_compile_features(pg_mc PRIVATE cxx_std_17)
target_compile_definitions(pg_mc PRIVATE PGMC_BUILD_SHARED)
target_compile_options(pg_mc PRIVATE -Wall -Wextra -ffp-contract=off)
target_link_libraries(pg_mc PRIVATE pg::grid pg::prob pg::math Threads::Threads)
set_target_properties(pg_mc PROPERTIES CXX_VISIBILITY_PRESET hidden OUTPUT_NAME pg_mc PREFIX ""
                      RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
