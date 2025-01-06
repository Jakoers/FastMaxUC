cmake_minimum_required(VERSION 3.22)

project(MaximumkTauClique)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED on)

# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra ")
# IF (CMAKE_SYSTEM_NAME MATCHES "Linux")
#     set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fno-omit-frame-pointer -fsanitize=address")
# ENDIF (CMAKE_SYSTEM_NAME MATCHES "Linux")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/lib)

# set(CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/externals/sanitizers-cmake/cmake" ${CMAKE_MODULE_PATH})
# find_package(Sanitizers)

# add_subdirectory(UncertainGraph)
include_directories(${PROJECT_SOURCE_DIR}/include)

set(SOURCR_DIR ${PROJECT_SOURCE_DIR}/src)
set(INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include)
set(TEST_DIR ${PROJECT_SOURCE_DIR}/test)
set(DATA_DIR ${PROJECT_SOURCE_DIR}/data)

add_library(UncertainGraph STATIC ${SOURCR_DIR}/UncertainGraph.cpp ${SOURCR_DIR}/CTCP.cpp)
target_link_libraries(UncertainGraph m)
target_compile_options(UncertainGraph PUBLIC -DLOGPROB)

add_library(algo STATIC ${SOURCR_DIR}/algo.cpp)
target_link_libraries(algo UncertainGraph)

add_executable(MaximumKTauClique ${SOURCR_DIR}/main.cpp)
target_link_libraries(MaximumKTauClique algo)

add_executable(CheckAns ${SOURCR_DIR}/checkAns.cpp)
target_link_libraries(CheckAns UncertainGraph)

# add_sanitizers(MaximumKTauClique)

# add_executable(branch ${SOURCR_DIR}/branch.cpp)
# target_link_libraries(branch algo)

# add_executable(dataProcess ${SOURCR_DIR}/dataProcess.cpp)
# target_link_libraries(dataProcess UncertainGraph)

add_executable(savetoFile ${SOURCR_DIR}/savetoFile.cpp)
target_link_libraries(savetoFile UncertainGraph)

add_executable(test_KTauClique ${TEST_DIR}/KtauClique.cpp)
target_link_libraries(test_KTauClique algo)

enable_testing()

add_subdirectory(test)
# add_test(NAME test_KTauClique COMMAND $<TARGET_FILE:test_KTauClique> ${DATA_DIR}/bio-CE-CX.bin)