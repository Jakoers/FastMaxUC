cmake_minimum_required(VERSION 3.22)

project(UncertainGraph)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED on)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/lib)

add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../Graph ${CMAKE_CURRENT_SOURCE_DIR}/../Graph/lib)
include_directories(${PROJECT_SOURCE_DIR}/include ${PROJECT_SOURCE_DIR}/../Graph/include)

set(SOURCR_DIR ${PROJECT_SOURCE_DIR}/src)
set(INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include)
set(TEST_DIR ${PROJECT_SOURCE_DIR}/test)
set(DATA_DIR ${PROJECT_SOURCE_DIR}/data)

add_library(UncertainGraph STATIC ${SOURCR_DIR}/UncertainGraph.cpp)
target_link_libraries(UncertainGraph Graph m)

add_executable(checkUGraph ${SOURCR_DIR}/main.cpp)
target_link_libraries(checkUGraph UncertainGraph)

enable_testing()

add_executable(test_readUGraph ${TEST_DIR}/readUGraph.cpp)
target_link_libraries(test_readUGraph UncertainGraph)
add_test(NAME test_readUGraph COMMAND $<TARGET_FILE:test_readUGraph> ${DATA_DIR}/graph1.txt)

add_executable(test_topK ${TEST_DIR}/topK.cpp)
target_link_libraries(test_topK UncertainGraph)
add_test(NAME test_topK COMMAND $<TARGET_FILE:test_topK> ${DATA_DIR}/graph1.txt)
