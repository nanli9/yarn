cmake_minimum_required(VERSION 3.24)
project(yarn LANGUAGES C CXX)

# Initial yarn configuration for "Simulating Knitted Cloth at the Yarn Level"
# (Kaldor, James, Marschner 2008), section 6. Initialisation only: no simulation.

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(eigen)
include(polyscope)

# C++20 is requested per target, so the fetched libraries keep their own standard.
add_library(yarn_options INTERFACE)
target_compile_features(yarn_options INTERFACE cxx_std_20)
set_target_properties(yarn_options PROPERTIES INTERFACE_CXX_EXTENSIONS OFF)
if(MSVC)
  target_compile_options(yarn_options INTERFACE /W4 /permissive- /utf-8)
else()
  target_compile_options(yarn_options INTERFACE -Wall -Wextra -Wpedantic)
endif()

# The knit model: template curve of the stitches and the B-spline fitted to it.
add_library(yarn_knit STATIC src/knit.cpp)
target_include_directories(yarn_knit PUBLIC include)
target_link_libraries(yarn_knit PUBLIC Eigen3::Eigen PRIVATE yarn_options)
set_target_properties(yarn_knit PROPERTIES CXX_EXTENSIONS OFF)
target_compile_features(yarn_knit PUBLIC cxx_std_20)

# Polyscope viewer with the knit-style drop-down.
add_executable(knit_viewer app/main.cpp)
target_link_libraries(knit_viewer PRIVATE yarn_knit polyscope yarn_options)

# Geometric self-check of the initial configuration (no window needed).
add_executable(knit_check tests/knit_check.cpp)
target_link_libraries(knit_check PRIVATE yarn_knit yarn_options)

enable_testing()
add_test(NAME knit_check COMMAND knit_check)
