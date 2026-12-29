# Polyscope 2.6.1 -- the viewer (https://polyscope.run), fetched and pinned.
# It brings glfw, imgui and glm as submodules, so the first configure is slow.

include_guard(GLOBAL)

if(TARGET polyscope)
  return()
endif()

include(FetchContent)

FetchContent_Declare(polyscope
  GIT_REPOSITORY https://github.com/nmwsharp/polyscope.git
  GIT_TAG        v2.6.1
  GIT_SHALLOW    TRUE
  SYSTEM)

# Polyscope 2.6 and its vendored glfw declare `cmake_minimum_required` values
# that CMake 4 refuses. This is the documented escape hatch; it is scoped to
# the fetched projects.
set(CMAKE_POLICY_VERSION_MINIMUM 3.5)

# Polyscope's bundled libraries have no explicit STATIC/SHARED type, and imgui
# exports no symbols, so the whole viewer dependency graph is kept static.
set(_yarn_saved_shared_defined FALSE)
if(DEFINED BUILD_SHARED_LIBS)
  set(_yarn_saved_shared_defined TRUE)
  set(_yarn_saved_shared "${BUILD_SHARED_LIBS}")
endif()
set(BUILD_SHARED_LIBS OFF)
FetchContent_MakeAvailable(polyscope)
if(_yarn_saved_shared_defined)
  set(BUILD_SHARED_LIBS "${_yarn_saved_shared}")
else()
  unset(BUILD_SHARED_LIBS)
endif()

unset(CMAKE_POLICY_VERSION_MINIMUM)

message(STATUS "Polyscope: fetched into ${polyscope_SOURCE_DIR}")
