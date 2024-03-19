cmake_minimum_required(VERSION 3.22)

project(Graph)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED on)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/lib)

include_directories(${PROJECT_SOURCE_DIR}/include)
set(SOURCR_DIR ${PROJECT_SOURCE_DIR}/src)
set(INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include)
set(TEST_DIR ${PROJECT_SOURCE_DIR}/test)
set(DATA_DIR ${PROJECT_SOURCE_DIR}/data)

add_library(Graph STATIC ${SOURCR_DIR}/Graph.cpp)
# add_library(Graph INTERFACE ${INCLUDE_DIR}/Graph.hpp)

# add_executable(checkGraph ${SOURCR_DIR}/main.cpp)
# target_link_libraries(checkGraph Graph)

enable_testing()

add_executable(test_readGraph ${TEST_DIR}/readGraph.cpp)
target_link_libraries(test_readGraph Graph)
add_test(NAME test_readGraph COMMAND $<TARGET_FILE:test_readGraph> ${DATA_DIR}/graph1.txt)

add_executable(test_inducedByVertices ${TEST_DIR}/inducedByVertices.cpp)
target_link_libraries(test_inducedByVertices Graph)
add_test(NAME test_inducedByVertices COMMAND $<TARGET_FILE:test_inducedByVertices> ${DATA_DIR}/graph1.txt)

add_executable(test_toDAG ${TEST_DIR}/toDAG.cpp)
target_link_libraries(test_toDAG Graph)
add_test(NAME test_toDAG COMMAND $<TARGET_FILE:test_toDAG> ${DATA_DIR}/graph1.txt)

add_executable(test_commonNeighbours ${TEST_DIR}/commonNeighbours.cpp)
target_link_libraries(test_commonNeighbours Graph)
add_test(NAME test_commonNeighbours COMMAND $<TARGET_FILE:test_toDAG> ${DATA_DIR}/graph1.txt)