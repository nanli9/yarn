# Eigen 3.4.0 -- header-only linear algebra, fetched and pinned to a tag.

include_guard(GLOBAL)

if(TARGET Eigen3::Eigen)
  return()
endif()

include(FetchContent)

FetchContent_Declare(eigen
  GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
  GIT_TAG        3.4.0
  GIT_SHALLOW    TRUE
  # Only the headers are needed. SOURCE_SUBDIR names a directory without a
  # CMakeLists.txt, so FetchContent downloads Eigen without configuring its
  # tests, docs and install rules; the target is declared below instead.
  SOURCE_SUBDIR  yarn-no-configure)

FetchContent_MakeAvailable(eigen)

add_library(eigen_headers INTERFACE)
add_library(Eigen3::Eigen ALIAS eigen_headers)
target_include_directories(eigen_headers SYSTEM INTERFACE "${eigen_SOURCE_DIR}")

message(STATUS "Eigen: fetched 3.4.0 into ${eigen_SOURCE_DIR}")
