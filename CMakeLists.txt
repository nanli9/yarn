cmake_minimum_required(VERSION 3.24)
project(yarn LANGUAGES C CXX)

# Yarn-level knitted cloth after "Simulating Knitted Cloth at the Yarn Level"
# (Kaldor, James, Marschner 2008): the initial yarn configuration (section 6),
# and the structure of the simulation (backward Euler as a minimisation, solved
# by Newton). The energies themselves are still placeholders.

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

# The simulation: a function to minimise and Newton (solvers/), the yarn as a
# mass matrix plus a sum of energy terms (models/, energies/), and backward
# Euler as the minimisation of an incremental potential (integrators/).
add_library(yarn_sim STATIC
  src/solvers/cholesky.cpp
  src/solvers/line_search.cpp
  src/solvers/newton.cpp
  src/energies/bending_energy.cpp
  src/energies/contact_energy.cpp
  src/models/yarn_system.cpp
  src/integrators/backward_euler.cpp)
target_link_libraries(yarn_sim PUBLIC yarn_knit PRIVATE yarn_options)
set_target_properties(yarn_sim PROPERTIES CXX_EXTENSIONS OFF)

# Polyscope viewer with the knit-style drop-down.
add_executable(knit_viewer app/main.cpp)
target_link_libraries(knit_viewer PRIVATE yarn_knit polyscope yarn_options)

# Geometric self-check of the initial configuration (no window needed).
add_executable(knit_check tests/knit_check.cpp)
target_link_libraries(knit_check PRIVATE yarn_knit yarn_options)

# Checks of the simulation structure (no window needed).
add_executable(sim_check tests/sim_check.cpp)
target_link_libraries(sim_check PRIVATE yarn_sim yarn_options)

enable_testing()
add_test(NAME knit_check COMMAND knit_check)
add_test(NAME sim_check COMMAND sim_check)
