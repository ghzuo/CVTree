# ~~~
# Copyright (c) 2026
# See the accompanying Manual for the contributors and the way to
# cite this work. Comments and suggestions welcome. Please contact
# Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
# 
# @Author: Dr. Guanghong Zuo
# @Date: 2026-05-21 Thursday 13:55:30
# @Last Modified By: Dr. Guanghong Zuo
# @Last Modified Time: 2026-06-26 Friday 20:19:49
# ~~~

# presetup
cmake_minimum_required(VERSION 3.24)
if(WIN32)
  set(VCPKG_TARGET_TRIPLET "x64-windows-static" CACHE STRING "")
endif()

project (CVTree)
enable_language(CXX)

## For Compile
##########################################################
SET(EXECUTABLE_OUTPUT_PATH ${PROJECT_BINARY_DIR}/bin)
SET(LIBRARY_OUTPUT_PATH ${PROJECT_BINARY_DIR}/lib)
LINK_DIRECTORIES(${LIBRARY_OUTPUT_PATH})
# SET(CMAKE_CXX_FLAGS "-Wall")
SET(CMAKE_VERBOSE_MAKEFILE on)

# using C++17
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

#### for diffenet os
if(MSVC)
  # For Debug
  add_compile_options("$<$<CONFIG:Debug>:/Od>")
  add_compile_options("$<$<CONFIG:Debug>:/Zi>")
  add_compile_options("$<$<CONFIG:Debug>:/RTC1>")
  add_compile_options("$<$<CONFIG:Debug>:/bigobj>")
  set(CMAKE_EXE_LINKER_FLAGS_DEBUG
    "${CMAKE_EXE_LINKER_FLAGS_DEBUG} /DEBUG:FULL")
  # For Release
  add_compile_options("$<$<CONFIG:Release>:/O2>")
  add_compile_options("$<$<CONFIG:Release>:/Oy>") 
  add_compile_options("$<$<CONFIG:Release>:/Ot>")
  add_compile_options("$<$<CONFIG:Release>:/GL>") 
  add_compile_options("$<$<CONFIG:Release>:/Gy>")   
  add_compile_options("$<$<CONFIG:Release>:/bigobj>") 
  add_compile_options("$<$<CONFIG:Release>:/Qpar>") 
  set(CMAKE_EXE_LINKER_FLAGS_RELEASE
    "${CMAKE_EXE_LINKER_FLAGS_RELEASE} /LTCG /OPT:REF /OPT:ICF /DEBUG:NONE")
  # C++17 definition
  add_compile_definitions(_HAS_STD_BYTE=0)
else()
  add_compile_options("$<$<CONFIG:Release>:-O3>")
  add_compile_options("$<$<CONFIG:Debug>:-g>")
  add_compile_options("$<$<CONFIG:Debug>:-O0>")
  add_compile_options("$<$<CONFIG:Debug>:-fno-inline>")
  add_compile_options("$<$<CONFIG:Debug>:-fno-omit-frame-pointer>")
endif()

# static option
option(STATIC "Build as a static library" OFF)
if(STATIC)
  message(STATUS "Building with STATIC=ON")
  if(APPLE)
    # set(CMAKE_EXE_LINKER_FLAGS "-static-openmp")
    set(CMAKE_FIND_LIBRARY_SUFFIXES .tbd .a .dylib)
    set(CMAKE_OSX_ARCHITECTURES
        "x86_64;arm64"
        CACHE STRING "" FORCE)
    set(CMAKE_OSX_DEPLOYMENT_TARGET
        "11.0"
        CACHE STRING "")
  elseif(UNIX OR LINUX)
    set(CMAKE_FIND_LIBRARY_SUFFIXES .a .so)
    set(CMAKE_EXE_LINKER_FLAGS "-static -static-libstdc++ -static-libgcc")
  elseif(WIN32)
    set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  else()
    message(FATAL_ERROR "Unknown platform")
  endif()
endif()

# if (APPLE) # for brew library on MacOS
#   list(APPEND CMAKE_FIND_ROOT_PATH "/usr/local/opt")
# endif ()

### use CANDA library
# if (NOT $ENV{CONDA_PREFIX} STREQUAL "")
#   message(STATUS "CURRENT CONDA PREFIX: $ENV{CONDA_PREFIX}")
#   include_directories(BEFORE $ENV{CONDA_PREFIX}/include)
#   link_directories(BEFORE $ENV{CONDA_PREFIX}/lib)
# endif ()

# Check the OPENMP
find_package(OpenMP)
if(OPENMP_FOUND)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
endif()

# Check required ZLIB
find_package(ZLIB REQUIRED)
link_directories(${ZLIB_LIBRARY_DIRS})
link_libraries(${ZLIB_LIBRARIES})

### find the nlohmann json
find_package(nlohmann_json 3.6 REQUIRED)

### Check HDF5
find_path(HDF5_INCLUDE NAMES H5Cpp.h)
find_library(HDF5_LIBRARY hdf5)
find_library(HDF5_CXX_LIBRARY hdf5_cpp)
if(HDF5_INCLUDE AND HDF5_LIBRARY AND HDF5_CXX_LIBRARY)
  ADD_DEFINITIONS("-D_HDF5")
  message("-- Found HDF5_CPP Include file: " ${HDF5_INCLUDE})
  INCLUDE_DIRECTORIES(${HDF5_INCLUDE})
  message("-- Found HDF5 Library: " ${HDF5_LIBRARY})
  LINK_LIBRARIES(${HDF5_LIBRARY})
  message("-- Found HDF5_CPP Library: " ${HDF5_CXX_LIBRARY})
  LINK_LIBRARIES(${HDF5_CXX_LIBRARY})
else()
  message("-- HDF5 format will not support!")
endif()

### Check NetCDF
find_path(NETCDF_INCLUDE netcdfcpp.h)
find_library(NETCDF_LIBRARY netcdf_c++)
if(NETCDF_INCLUDE AND NETCDF_LIBRARY)
  ADD_DEFINITIONS("-D_NETCDF")
  message("-- Found NETCDF_CPP Include file: " ${NETCDF_INCLUDE})
  INCLUDE_DIRECTORIES(${NETCDF_INCLUDE})
  message("-- Found NETCDF Library: " ${NETCDF_LIBRARY})
  LINK_LIBRARIES(${NETCDF_LIBRARY})
else()
  message("-- netCDF format will not support!")
endif()

## check argparse
find_path(ARGPARSE_INCLUDE_DIR argparse/argparse.hpp)
if(ARGPARSE_INCLUDE_DIR)
  message(STATUS "Found argparse: ${ARGPARSE_INCLUDE_DIR}")
  include_directories(${ARGPARSE_INCLUDE_DIR})
else()
  message(STATUS "argparse not found, downloading...")
  include(FetchContent)
  FetchContent_Declare(
    argparse
    GIT_REPOSITORY https://github.com/p-ranav/argparse.git
    GIT_TAG        v3.1
  )
  FetchContent_MakeAvailable(argparse)
  include_directories(${argparse_SOURCE_DIR}/include)
endif()

## ADD the SUBDIRECTORIES
ADD_SUBDIRECTORY(kit)
ADD_SUBDIRECTORY(cv)
ADD_SUBDIRECTORY(dmtr)
ADD_SUBDIRECTORY(cvtree)
ADD_SUBDIRECTORY(scale)
