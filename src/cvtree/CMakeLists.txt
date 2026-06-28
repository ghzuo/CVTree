# ~~~
# Copyright (c) 2026
# See the accompanying Manual for the contributors and the way to
# cite this work. Comments and suggestions welcome. Please contact
# Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
# 
# @Author: Dr. Guanghong Zuo
# @Date: 2025-12-06 Saturday 14:35:00
# @Last Modified By: Dr. Guanghong Zuo
# @Last Modified Time: 2026-06-26 10:34:40
# ~~~

include_directories(${CMAKE_SOURCE_DIR}/kit)
include_directories(${CMAKE_SOURCE_DIR}/cv)
include_directories(${CMAKE_SOURCE_DIR}/dmtr)

SET(G2CV_SRC ${DMTRHEADS} g2cv.h g2cv.cpp)
ADD_EXECUTABLE(g2cv ${G2CV_SRC})
TARGET_LINK_LIBRARIES(g2cv dmtr cv kit OpenMP::OpenMP_CXX)

SET(CVDUMP_SRC ${DMTRHEADS} cvdump.cpp)
ADD_EXECUTABLE(cvdump ${CVDUMP_SRC})
TARGET_LINK_LIBRARIES(cvdump dmtr cv kit)

SET(DIST_SRC ${DMTRHEADS} stephandle.cpp stephandle.h cv2dm.h cv2dm.cpp)
ADD_EXECUTABLE(cv2dm ${DIST_SRC})
TARGET_LINK_LIBRARIES(cv2dm dmtr cv kit OpenMP::OpenMP_CXX)

SET(CVTREE_SRC ${DMTRHEADS} ${CVHEADS} ${KITHEADS}
  stephandle.cpp stephandle.h cvtree.h cvtree.cpp)
ADD_EXECUTABLE(cvtree ${CVTREE_SRC})
TARGET_LINK_LIBRARIES(cvtree dmtr cv kit OpenMP::OpenMP_CXX)

SET(MKDB_SRC ${KITHEADS} ${DMTRHEADS} ${CVHEADS}
    mkdb.h mkdb.cpp stephandle.cpp stephandle.h)
ADD_EXECUTABLE(mkdb ${MKDB_SRC})
TARGET_LINK_LIBRARIES(mkdb dmtr cv kit OpenMP::OpenMP_CXX)

INSTALL(TARGETS g2cv cvdump cv2dm cvtree mkdb
  RUNTIME DESTINATION bin)
