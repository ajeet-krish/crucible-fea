cmake_minimum_required(VERSION 3.15)
project(CrucibleFEA VERSION 1.0.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(_crucible_top_level ON)
else()
  set(_crucible_top_level OFF)
endif()

if(_crucible_top_level AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(CRUCIBLE_ENABLE_EIGEN "Enable Eigen3 sparse direct LDLT backend" ON)
option(CRUCIBLE_ENABLE_CHOLMOD "Build optional CHOLMOD solver backend plugin when found" ON)
option(CRUCIBLE_ENABLE_MUMPS "Build optional MUMPS solver backend plugin when found" ON)
option(CRUCIBLE_REQUIRE_BACKENDS "Fail configure when an enabled optional solver backend is not found" OFF)
option(CRUCIBLE_BUILD_CLI "Build the crucible CLI executable" ${_crucible_top_level})
option(CRUCIBLE_BUILD_TESTS "Build Google Test suite and CTest targets" ${_crucible_top_level})

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# Optional Homebrew libomp discovery on Apple Silicon / Intel
if(APPLE AND NOT DEFINED OpenMP_ROOT)
  foreach(_omp_candidate /opt/homebrew/opt/libomp /usr/local/opt/libomp)
    if(EXISTS "${_omp_candidate}/include/omp.h")
      set(OpenMP_ROOT "${_omp_candidate}")
      break()
    endif()
  endforeach()
endif()

find_package(OpenMP REQUIRED)
find_package(ZLIB QUIET)

# Optional Eigen3 detection for sparse direct LDLT
set(CRUCIBLE_HAS_EIGEN 0)
set(EIGEN3_INCLUDE_DIR "")
if(CRUCIBLE_ENABLE_EIGEN)
  find_package(Eigen3 3.3 QUIET NO_MODULE)
  if(Eigen3_FOUND)
    set(CRUCIBLE_HAS_EIGEN 1)
  else()
    if(EXISTS "/opt/homebrew/include/eigen3/Eigen/Sparse")
      set(EIGEN3_INCLUDE_DIR "/opt/homebrew/include/eigen3")
    elseif(EXISTS "/usr/local/include/eigen3/Eigen/Sparse")
      set(EIGEN3_INCLUDE_DIR "/usr/local/include/eigen3")
    elseif(EXISTS "/usr/include/eigen3/Eigen/Sparse")
      set(EIGEN3_INCLUDE_DIR "/usr/include/eigen3")
    else()
      find_path(EIGEN3_INCLUDE_DIR Eigen/Sparse)
    endif()
    if(EIGEN3_INCLUDE_DIR)
      set(CRUCIBLE_HAS_EIGEN 1)
    endif()
  endif()
endif()

set(FEA_HEADERS
  src/acceptance.hpp
  src/buckling.hpp
  src/cli_run.hpp
  src/contact.hpp
  src/convergence_analysis.hpp
  src/crucible_c.h
  src/dynamics.hpp
  src/elements.hpp
  src/elements_3d.hpp
  src/explanation.hpp
  src/fea.hpp
  src/fea_types.hpp
  src/gmsh_io.hpp
  src/hash.hpp
  src/job.hpp
  src/json.hpp
  src/loads_3d.hpp
  src/locking_mitigation.hpp
  src/mcp.hpp
  src/mesh.hpp
  src/nonlinear.hpp
  src/plasticity.hpp
  src/plots.hpp
  src/png.hpp
  src/postprocess.hpp
  src/preconditioners.hpp
  src/registry.hpp
  src/resource_estimate.hpp
  src/runtime.hpp
  src/solver.hpp
  src/solver_backend.hpp
  src/sparse.hpp
  src/surface_exchange.hpp
  src/thermal.hpp
  src/thermal_3d.hpp
  src/verification.hpp
  src/vtk_export.hpp
  src/vv.hpp
)

set(CRUCIBLE_BACKEND_SOURCES src/solver_backend.cpp src/crucible_c.cpp)
set(CRUCIBLE_CHOLMOD_FOUND OFF)
set(CRUCIBLE_MUMPS_FOUND OFF)
if(CRUCIBLE_ENABLE_CHOLMOD AND CRUCIBLE_HAS_EIGEN)
  find_path(CHOLMOD_INCLUDE_DIR NAMES cholmod.h PATH_SUFFIXES suitesparse)
  find_library(CHOLMOD_LIBRARY NAMES cholmod)
  if(CHOLMOD_INCLUDE_DIR AND CHOLMOD_LIBRARY)
    set(CRUCIBLE_CHOLMOD_FOUND ON)
    list(APPEND CRUCIBLE_BACKEND_SOURCES src/backend_cholmod.cpp)
  endif()
endif()
if(CRUCIBLE_ENABLE_MUMPS)
  find_path(MUMPS_INCLUDE_DIR NAMES dmumps_c.h PATH_SUFFIXES mumps_seq mumps)
  find_library(MUMPS_LIBRARY NAMES dmumps_seq dmumps)
  find_library(MUMPS_COMMON_LIBRARY NAMES mumps_common_seq mumps_common)
  find_library(MUMPS_PORD_LIBRARY NAMES pord_seq pord)
  find_library(MUMPS_MPISEQ_LIBRARY NAMES mpiseq_seq mpiseq)
  if(MUMPS_INCLUDE_DIR AND MUMPS_LIBRARY AND MUMPS_COMMON_LIBRARY)
    set(CRUCIBLE_MUMPS_FOUND ON)
    list(APPEND CRUCIBLE_BACKEND_SOURCES src/backend_mumps.cpp)
  endif()
endif()
if(CRUCIBLE_REQUIRE_BACKENDS)
  if(CRUCIBLE_ENABLE_CHOLMOD AND NOT CRUCIBLE_CHOLMOD_FOUND)
    message(FATAL_ERROR "CRUCIBLE_REQUIRE_BACKENDS: CHOLMOD was requested but not found")
  endif()
  if(CRUCIBLE_ENABLE_MUMPS AND NOT CRUCIBLE_MUMPS_FOUND)
    message(FATAL_ERROR "CRUCIBLE_REQUIRE_BACKENDS: MUMPS was requested but not found")
  endif()
endif()

add_library(crucible_fea STATIC src/crucible_fea.cpp ${CRUCIBLE_BACKEND_SOURCES} ${FEA_HEADERS})
add_library(crucible-fea::crucible_fea ALIAS crucible_fea)
if(CRUCIBLE_CHOLMOD_FOUND)
  message(STATUS "CrucibleFEA: optional CHOLMOD backend ENABLED")
  target_compile_definitions(crucible_fea PRIVATE CRUCIBLE_HAS_CHOLMOD=1)
  target_include_directories(crucible_fea PRIVATE ${CHOLMOD_INCLUDE_DIR})
  target_link_libraries(crucible_fea PRIVATE ${CHOLMOD_LIBRARY})
else()
  message(STATUS "CrucibleFEA: optional CHOLMOD backend not built")
endif()
if(CRUCIBLE_MUMPS_FOUND)
  message(STATUS "CrucibleFEA: optional MUMPS backend ENABLED")
  target_compile_definitions(crucible_fea PRIVATE CRUCIBLE_HAS_MUMPS=1)
  target_include_directories(crucible_fea PRIVATE ${MUMPS_INCLUDE_DIR})
  target_link_libraries(crucible_fea PRIVATE ${MUMPS_LIBRARY} ${MUMPS_COMMON_LIBRARY})
  if(MUMPS_PORD_LIBRARY)
    target_link_libraries(crucible_fea PRIVATE ${MUMPS_PORD_LIBRARY})
  endif()
  if(MUMPS_MPISEQ_LIBRARY)
    target_link_libraries(crucible_fea PRIVATE ${MUMPS_MPISEQ_LIBRARY})
  endif()
else()
  message(STATUS "CrucibleFEA: optional MUMPS backend not built")
endif()
target_include_directories(crucible_fea PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/crucible>)
target_link_libraries(crucible_fea PUBLIC OpenMP::OpenMP_CXX)

if(CRUCIBLE_HAS_EIGEN)
  message(STATUS "CrucibleFEA: Eigen3 sparse direct backend ENABLED")
  target_compile_definitions(crucible_fea PRIVATE CRUCIBLE_HAS_EIGEN=1)
  if(Eigen3_FOUND)
    get_target_property(_eigen_inc Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
    if(_eigen_inc)
      target_include_directories(crucible_fea PRIVATE ${_eigen_inc})
    else()
      find_path(_eigen_fallback Eigen/Sparse)
      if(_eigen_fallback)
        target_include_directories(crucible_fea PRIVATE ${_eigen_fallback})
      endif()
    endif()
  elseif(EIGEN3_INCLUDE_DIR)
    target_include_directories(crucible_fea PRIVATE ${EIGEN3_INCLUDE_DIR})
  endif()
else()
  message(STATUS "CrucibleFEA: Eigen3 not found, using built-in Cholesky + CG")
endif()

if(CRUCIBLE_BUILD_CLI)
  add_executable(crucible src/main_crucible.cpp)
  target_link_libraries(crucible PRIVATE crucible_fea)
  if(CMAKE_BUILD_TYPE STREQUAL "Release" AND NOT MSVC)
    target_compile_options(crucible PRIVATE -ffunction-sections -fdata-sections)
    if(APPLE)
      target_link_options(crucible PRIVATE -Wl,-dead_strip)
    else()
      target_link_options(crucible PRIVATE -Wl,--gc-sections)
    endif()
  endif()
  if(ZLIB_FOUND)
    target_compile_definitions(crucible PRIVATE CRUCIBLE_HAS_ZLIB=1)
    target_link_libraries(crucible PRIVATE ZLIB::ZLIB)
  endif()
endif()

if(CRUCIBLE_BUILD_TESTS)
  include(FetchContent)
  FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.zip
  )
  set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(googletest)

  enable_testing()
  add_executable(FEA_Tests tests/fea_test.cpp)
  target_link_libraries(FEA_Tests PRIVATE crucible_fea GTest::gtest_main)
  target_compile_definitions(FEA_Tests PRIVATE
    CRUCIBLE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  if(ZLIB_FOUND)
    target_compile_definitions(FEA_Tests PRIVATE CRUCIBLE_HAS_ZLIB=1)
    target_link_libraries(FEA_Tests PRIVATE ZLIB::ZLIB)
  endif()
  add_test(NAME crucible_tests COMMAND FEA_Tests)
  set_tests_properties(crucible_tests PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

  add_executable(c_abi_smoke tests/c_abi_smoke.c)
  set_target_properties(c_abi_smoke PROPERTIES LINKER_LANGUAGE CXX)
  target_link_libraries(c_abi_smoke PRIVATE crucible_fea)
  add_test(NAME crucible_c_abi_smoke COMMAND c_abi_smoke)
endif()

# ------------------------------------------------------------------
# Install, export and package configuration for consumers and case studies
# ------------------------------------------------------------------
install(TARGETS crucible_fea EXPORT crucible-fea-targets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/crucible)
if(CRUCIBLE_BUILD_CLI)
  install(TARGETS crucible RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
install(FILES ${FEA_HEADERS} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/crucible)
install(EXPORT crucible-fea-targets
  FILE crucible-fea-targets.cmake
  NAMESPACE crucible-fea::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/crucible-fea)
configure_package_config_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/cmake/crucible-fea-config.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/crucible-fea-config.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/crucible-fea)
write_basic_package_version_file(
  ${CMAKE_CURRENT_BINARY_DIR}/crucible-fea-config-version.cmake
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion)
install(FILES
  ${CMAKE_CURRENT_BINARY_DIR}/crucible-fea-config.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/crucible-fea-config-version.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/crucible-fea)
