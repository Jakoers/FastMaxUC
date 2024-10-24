cmake_minimum_required(VERSION 3.22)

project(UncertainGraph)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED on)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/lib)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra")
IF (NOT CMAKE_SYSTEM_NAME MATCHES "Windows")
    set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fno-omit-frame-pointer -fsanitize=address")
ENDIF (CMAKE_SYSTEM_NAME MATCHES "Windows")
# set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -O0")


include_directories(${PROJECT_SOURCE_DIR}/include)

set(SOURCR_DIR ${PROJECT_SOURCE_DIR}/src)
set(INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include)
set(TEST_DIR ${PROJECT_SOURCE_DIR}/test)
set(DATA_DIR ${PROJECT_SOURCE_DIR}/data)

add_library(UncertainGraph STATIC ${SOURCR_DIR}/UncertainGraph.cpp ${SOURCR_DIR}/CTCP.cpp)
target_link_libraries(UncertainGraph m)
target_compile_options(UncertainGraph PUBLIC -DLOGPROB)

# add_library(CTCP STATIC ${SOURCR_DIR}/CTCP.cpp)

add_executable(checkUGraph ${SOURCR_DIR}/main.cpp)
target_link_libraries(checkUGraph UncertainGraph)

enable_testing()
add_executable(test_readGraph ${TEST_DIR}/readGraph.cpp)
target_link_libraries(test_readGraph UncertainGraph)
add_test(NAME test_readGraph COMMAND $<TARGET_FILE:test_readGraph> ${DATA_DIR}/graph1.txt)

add_executable(test_inducedByVertices ${TEST_DIR}/inducedByVertices.cpp)
target_link_libraries(test_inducedByVertices UncertainGraph)
add_test(NAME test_inducedByVertices COMMAND $<TARGET_FILE:test_inducedByVertices> ${DATA_DIR}/graph1.txt)

add_executable(test_topKTauCore ${TEST_DIR}/topKTauCore.cpp)
target_link_libraries(test_topKTauCore UncertainGraph)
add_test(NAME test_topKTauCore COMMAND $<TARGET_FILE:test_topKTauCore> ${DATA_DIR}/graph1.txt)

add_executable(test_topKTauTruss ${TEST_DIR}/topKTauTruss.cpp)
target_link_libraries(test_topKTauTruss UncertainGraph)
add_test(NAME test_topKTauTruss COMMAND $<TARGET_FILE:test_topKTauTruss> ${DATA_DIR}/graph1.txt)

add_executable(test_topKCoreDecompostion ${TEST_DIR}/topKCoreDecompostion.cpp)
target_link_libraries(test_topKCoreDecompostion UncertainGraph)
add_test(NAME test_topKCoreDecompostion COMMAND $<TARGET_FILE:test_topKCoreDecompostion> ${DATA_DIR}/graph1.txt)

add_executable(test_coloring ${TEST_DIR}/coloring.cpp)
target_link_libraries(test_coloring UncertainGraph)
add_test(NAME test_coloring COMMAND $<TARGET_FILE:test_coloring> ${DATA_DIR}/graph1.txt)

add_executable(test_CTCP ${TEST_DIR}/CTCPtest.cpp)
target_link_libraries(test_CTCP UncertainGraph)
add_test(NAME test_CTCP COMMAND $<TARGET_FILE:test_CTCP> ${DATA_DIR}/CTCPTest.txt)