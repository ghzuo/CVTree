# ~~~
# Copyright (c) 2026
# See the accompanying Manual for the contributors and the way to
# cite this work. Comments and suggestions welcome. Please contact
# Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
#
# @Author: Dr. Guanghong Zuo
# @Date: 2025-12-06 Saturday 14:35:00
# @Last Modified By: Dr. Guanghong Zuo
# @Last Modified Time: 2026-06-26 10:23:16
# ~~~

include_directories(${CMAKE_SOURCE_DIR}/kit)
include_directories(${CMAKE_SOURCE_DIR}/cv)

set(DMTRHEADS
    distmatrix.h
    tree.h
    treemeth.h
    setsym.h
    marktree.h
    sampling.h
    sampleMeth.h)

set(LIBDMTR_SRC
    ${DMTRHEADS}
    distmatrix.cpp
    tree.cpp
    treemeth.cpp
    marktree.cpp
    sampling.cpp
    sampleMeth.cpp)

set(GETDIST_SRC ${DMTRHEADS} getdist.cpp)
set(MCONV_SRC ${DMTRHEADS} mconv.cpp)
set(DIFFMTX_SRC ${DMTRHEADS} diffMatrix.cpp)

set(TREEDIST_SRC ${DMTRHEADS} treedist.h treedist.cpp)
set(TREEBOOT_SRC ${DMTRHEADS} treeboot.h treeboot.cpp)

set(DM2TREE_SRC ${DMTRHEADS} dm2tree.h dm2tree.cpp)

add_library(dmtr STATIC ${LIBDMTR_SRC})

add_executable(getdist ${GETDIST_SRC})
target_link_libraries(getdist dmtr cv kit OpenMP::OpenMP_CXX)

add_executable(mconv ${MCONV_SRC})
target_link_libraries(mconv dmtr cv kit OpenMP::OpenMP_CXX)

add_executable(diffmtx ${DIFFMTX_SRC})
target_link_libraries(diffmtx dmtr cv kit OpenMP::OpenMP_CXX)

add_executable(treedist ${TREEDIST_SRC})
target_link_libraries(treedist dmtr cv kit OpenMP::OpenMP_CXX)

add_executable(treeboot ${TREEBOOT_SRC})
target_link_libraries(treeboot dmtr cv kit OpenMP::OpenMP_CXX)

add_executable(dm2tree ${DM2TREE_SRC})
target_link_libraries(dm2tree dmtr cv kit OpenMP::OpenMP_CXX)

install(
  TARGETS getdist
          diffmtx
          treedist
          dm2tree
          mconv
  RUNTIME DESTINATION bin)
