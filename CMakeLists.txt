cmake_minimum_required(VERSION 3.22)

project(MaximumkTauClique)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED on)
# set(CMAKE_CXX_FLAGS "-O3")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/lib)

add_subdirectory(UncertainGraph)
include_directories(${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/UncertainGraph/include)

# add_subdirectory(Graph)
set(SOURCR_DIR ${PROJECT_SOURCE_DIR}/src)
set(INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include)
set(TEST_DIR ${PROJECT_SOURCE_DIR}/test)
set(DATA_DIR ${PROJECT_SOURCE_DIR}/data)

add_library(algo STATIC ${SOURCR_DIR}/algo.cpp)
target_link_libraries(algo UncertainGraph)

add_executable(MaximumKTauClique ${SOURCR_DIR}/main.cpp)
target_link_libraries(MaximumKTauClique algo)

add_executable(dataProcess ${SOURCR_DIR}/dataProcess.cpp)
target_link_libraries(dataProcess UncertainGraph)

# enable_testing()
add_executable(test_KTauClique ${TEST_DIR}/KtauClique.cpp)
target_link_libraries(test_KTauClique algo)
# add_test(NAME test_KTauClique COMMAND $<TARGET_FILE:test_KTauClique> ${DATA_DIR}/graph.txt)