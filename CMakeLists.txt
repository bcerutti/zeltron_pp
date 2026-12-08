cmake_minimum_required(VERSION 3.16)
set(CMAKE_BUILD_TYPE Release)
set(CMAKE_CXX_STANDARD 20)

project(zeltron VERSION 1.0.0)

# Git version
execute_process(
    COMMAND git rev-parse --short HEAD
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_VERSION
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

# Generate header file from template file git_version.hpp.in
configure_file(
    ${CMAKE_SOURCE_DIR}/src/git_version.hpp.in
    ${CMAKE_SOURCE_DIR}/src/git_version.hpp
    @ONLY
)

set(Zeltron_LOOP_PATTERN "Default" CACHE STRING "Loop pattern for zeltron_for")
set_property(CACHE Zeltron_LOOP_PATTERN PROPERTY STRINGS Default SIMD Range MDRange TeamPolicy TeamPolicyInnerVector)

#Zeltron requires Cuda Lambdas
if(Kokkos_ENABLE_CUDA)
  set(Kokkos_ENABLE_CUDA_LAMBDA ON CACHE BOOL "Zeltron requires lambdas on Cuda" FORCE)
endif()

add_subdirectory(./src/kokkos ./build/kokkos)

add_executable(zeltron)
add_subdirectory(./src ./build)

#MPI
if(Zeltron_MPI)
  add_compile_definitions("WITH_MPI")
  find_package(MPI REQUIRED)
  target_link_libraries(zeltron MPI::MPI_CXX)
endif()

#Loop type
if(${Zeltron_LOOP_PATTERN} STREQUAL "SIMD")
  if(Kokkos_ENABLE_OPENMP)
    message(ERROR "SIMD loop pattern is incompatible with OPENMP")
  endif()
  if(Kokkos_ENABLE_CUDA)
    message(ERROR "SIMD loop pattern is incompatible with Cuda")
  endif()
  if(Kokkos_ENABLE_HIP)
    message(ERROR "SIMD loop pattern is incompatible with HIP")
  endif()
  add_compile_definitions("LOOP_PATTERN_SIMD")
elseif(${Zeltron_LOOP_PATTERN} STREQUAL "Range")
  add_compile_definitions("LOOP_PATTERN_1DRANGE")
elseif(${Zeltron_LOOP_PATTERN} STREQUAL "MDRange")
  add_compile_definitions("LOOP_PATTERN_MDRANGE")
elseif(${Zeltron_LOOP_PATTERN} STREQUAL "TeamPolicy")
  add_compile_definitions("LOOP_PATTERN_TPX")
elseif(${Zeltron_LOOP_PATTERN} STREQUAL "TeamPolicyInnerVector")
  add_compile_definitions("LOOP_PATTERN_TPTTRTVR")
elseif(NOT ${Zeltron_LOOP_PATTERN} STREQUAL "Default")
  message(ERROR "Unknown loop Pattern")
endif()

target_include_directories(zeltron PUBLIC
                           ./src/kokkos/core/src
                           ./src
                           )

target_link_libraries(zeltron Kokkos::kokkos)
