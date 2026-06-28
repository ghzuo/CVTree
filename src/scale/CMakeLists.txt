# ~~~
# Copyright (c) 2026
# See the accompanying Manual for the contributors and the way to
# cite this work. Comments and suggestions welcome. Please contact
# Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
#
# @Author: Dr. Guanghong Zuo
# @Date: 2026-05-23 Saturday 11:01:30
# @Last Modified By: Dr. Guanghong Zuo
# @Last Modified Time: 2026-06-26 10:38:08
# ~~~

include_directories("../kit")
include_directories("../dmtr")

set(CVXHEADS
    readgenome.h
    kstring.h
    cvmeth.h
    cvbrick.h
    cvcache.h
    cvarray.h
    distmeth4cva.h)
set(LIBCVX_SRC
    ${CVXHEADS}
    readgenome.cpp
    kstring.cpp
    cvbrick.cpp
    cvcache.cpp
    cvarray.cpp
    distmeth4cva.cpp
    cvmeth.cpp)
add_library(cvx STATIC ${LIBCVX_SRC})

set(G2CVA_SRC ${CVXHEADS} g2cva.h g2cva.cpp)
add_executable(g2cva ${G2CVA_SRC})
target_link_libraries(g2cva cvx dmtr kit OpenMP::OpenMP_CXX)

set(CVXDUMP_SRC ${CVXHEADS} cvxdump.cpp)
add_executable(cvxdump ${CVXDUMP_SRC})
target_link_libraries(cvxdump cvx dmtr kit)

set(EXTRACTONECV_SRC ${CVXHEADS} extractOneCV.cpp)
add_executable(extOneCV ${EXTRACTONECV_SRC})
target_link_libraries(extOneCV cvx dmtr kit OpenMP::OpenMP_CXX)

set(CVDB2DM_SRC ${CVXHEADS} cva2dm.h cva2dm.cpp)
add_executable(cva2dm ${CVDB2DM_SRC})
target_link_libraries(cva2dm cvx dmtr kit OpenMP::OpenMP_CXX)

set(CVTREESCALE_SRC ${CVXHEADS} cvtreescale.h cvtreescale.cpp)
add_executable(cvtreeScl ${CVTREESCALE_SRC})
target_link_libraries(cvtreeScl cvx dmtr kit OpenMP::OpenMP_CXX)

install(TARGETS g2cva cvxdump extOneCV cva2dm cvtreeScl RUNTIME DESTINATION bin)
