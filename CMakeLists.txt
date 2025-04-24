cmake_minimum_required(VERSION 3.22)

project(MaximumkTauClique CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED on)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -march=native")
# IF (CMAKE_SYSTEM_NAME MATCHES "Linux")
#     set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fno-omit-frame-pointer -fsanitize=address")
# ENDIF (CMAKE_SYSTEM_NAME MATCHES "Linux")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/lib)

include_directories(${PROJECT_SOURCE_DIR}/include)

set(SOURCE_DIR ${PROJECT_SOURCE_DIR}/src)
set(INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include)
set(TEST_DIR ${PROJECT_SOURCE_DIR}/test)
set(DATA_DIR ${PROJECT_SOURCE_DIR}/data)

add_library(Prob_t INTERFACE ${INCLUDE_DIR}/prob.hpp)
if(LOGPROB)
    target_link_libraries(Prob_t INTERFACE m)
endif()

add_library(UncertainGraph STATIC ${SOURCE_DIR}/UncertainGraph.cpp)
# add_library(UncertainGraph STATIC ${SOURCE_DIR}/UncertainGraph.cpp ${SOURCE_DIR}/CTCP.cpp)
target_link_libraries(UncertainGraph PUBLIC Prob_t)

add_library(algo STATIC ${SOURCE_DIR}/algo.cpp)
target_link_libraries(algo PUBLIC Prob_t)

add_executable(MaximumKTauClique ${SOURCE_DIR}/main.cpp)
target_link_libraries(MaximumKTauClique algo UncertainGraph)

add_executable(CheckAns ${SOURCE_DIR}/checkAns.cpp)
target_link_libraries(CheckAns UncertainGraph)

enable_testing()

add_subdirectory(test)