cmake_minimum_required(VERSION 3.16)

enable_testing()

# --- edit zone begin ---
set(test_items graph)

set(graph_count 7)
# --- edit zone end ---

foreach(test_item ${test_items})
    if(NOT DEFINED "${test_item}_count")
        set(${test_item}_count "1")
    endif()
    set(${test_item}_parts "")
    math(EXPR max_number "${${test_item}_count} - 1")
    foreach(i RANGE 0 ${max_number})
        list(APPEND ${test_item}_parts ${i})
    endforeach()
endforeach()

foreach(test_item ${test_items})
    add_executable(test_${test_item} test_${test_item}.cpp)
    target_link_libraries(test_${test_item} PRIVATE UncertainGraph)
    foreach(part ${${test_item}_parts})
        add_test(NAME test_${test_item}_${part}
        COMMAND $<TARGET_FILE:test_${test_item}> ${DATA_DIR}/graph.data ${part})
        set_tests_properties(test_${test_item}_${part} PROPERTIES FAIL_REGULAR_EXPRESSION "ERROR;FAIL;Test failed")
    endforeach()
endforeach()