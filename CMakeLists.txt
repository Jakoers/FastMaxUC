cmake_minimum_required(VERSION 3.22)

project(FastMaxUC CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED on)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/lib)

include_directories(${PROJECT_SOURCE_DIR}/include)

set(SOURCE_DIR ${PROJECT_SOURCE_DIR}/src)
set(INCLUDE_DIR ${PROJECT_SOURCE_DIR}/include)
set(TEST_DIR ${PROJECT_SOURCE_DIR}/test)
set(DATA_DIR ${PROJECT_SOURCE_DIR}/data)

if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra -march=native)
    if ((CMAKE_BUILD_TYPE STREQUAL "Debug") AND NOT MINGW)
        add_compile_options(-fno-omit-frame-pointer -fsanitize=address)
        add_link_options(-fsanitize=address)
    endif()
endif()

# MSVC
if (MSVC)
    add_compile_options(/W4 /permissive- /Zc:preprocessor /utf-8)
    if (CMAKE_BUILD_TYPE STREQUAL "Debug")
        add_compile_options(/fsanitize=address)
        add_link_options(/INFERASANLIBS /fsanitize=address)
    endif()
endif()


add_library(Prob_t INTERFACE ${INCLUDE_DIR}/prob.hpp)
if(LOGPROB)
    message("enable LOGPROB")
    target_compile_definitions(Prob_t INTERFACE LOGPROB=1)
    target_link_libraries(Prob_t INTERFACE m)
else()
    message("disable LOGPROB")
    target_compile_definitions(Prob_t INTERFACE LOGPROB=0)
endif()

add_library(UncertainGraph STATIC ${SOURCE_DIR}/UncertainGraph.cpp ${SOURCE_DIR}/CTCP.cpp)
target_link_libraries(UncertainGraph PUBLIC Prob_t)

add_library(algo STATIC ${SOURCE_DIR}/algo.cpp)
target_link_libraries(algo PUBLIC Prob_t)

add_executable(FastMaxUC ${SOURCE_DIR}/main.cpp)
target_link_libraries(FastMaxUC algo UncertainGraph)

add_executable(CheckAns ${SOURCE_DIR}/checkAns.cpp)
target_link_libraries(CheckAns UncertainGraph)

enable_testing()

add_subdirectory(test)