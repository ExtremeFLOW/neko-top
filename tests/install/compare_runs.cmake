# Compare a run of examples/installed_rugby_ball with one of
# examples/rugby_ball, as check_installed_example.cmake does, which includes
# this file. It can also be run on its own:
#
#   cmake -DRUN_EXAMPLE=<dir> -DRUN_REFERENCE=<dir> -DITERATIONS=<n> \
#         -P compare_runs.cmake
#
# Every field file and steady_state_data.csv of the reference run must be
# identical, byte for byte, in the example run. optimization_data.csv must
# log every iteration, with the columns of the reference but for those of
# the volume constraint, logged as `User volume` in place of
# `Volume constraint` and without `Volume constraint.volume`, and the same
# values in every column.

if (DEFINED RUN_EXAMPLE)
    set(run_example ${RUN_EXAMPLE})
    set(run_reference ${RUN_REFERENCE})
endif()

file(GLOB reference_files RELATIVE ${run_reference}
    ${run_reference}/*.f[0-9][0-9][0-9][0-9][0-9]
    ${run_reference}/steady_state_data.csv)
list(LENGTH reference_files n_files)
if (n_files EQUAL 0)
    message(FATAL_ERROR "FAIL: the reference run wrote no field files")
endif()
foreach(file IN LISTS reference_files)
    execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files
        ${run_reference}/${file} ${run_example}/${file}
        RESULT_VARIABLE differ)
    if (differ)
        message(FATAL_ERROR "FAIL: ${file} differs from the reference")
    endif()
endforeach()

# Read optimization_data.csv in `dir`, as a list of its stripped header
# entries in `header_var`, and its lines in `lines_var`.
function(read_log dir header_var lines_var)
    file(STRINGS ${dir}/optimization_data.csv lines)
    list(POP_FRONT lines header)
    string(REPLACE "," ";" header "${header}")
    list(TRANSFORM header STRIP)
    set(${header_var} "${header}" PARENT_SCOPE)
    set(${lines_var} "${lines}" PARENT_SCOPE)
endfunction()

read_log(${run_example} example_header example_lines)
read_log(${run_reference} reference_header reference_lines)

# The header of the reference, with the columns of the volume constraint
# as the example logs them
set(expected_header "${reference_header}")
list(REMOVE_ITEM expected_header "Volume constraint.volume")
list(TRANSFORM expected_header REPLACE "^Volume constraint$" "User volume")
if (NOT example_header STREQUAL expected_header)
    message(FATAL_ERROR "FAIL: the example logs the columns "
        "${example_header}, expected ${expected_header}")
endif()
list(LENGTH example_header n_columns)
list(LENGTH reference_header n_reference_columns)

list(LENGTH example_lines n_example)
list(LENGTH reference_lines n_reference)
math(EXPR expected "${ITERATIONS} + 1")
if (NOT n_example EQUAL expected OR NOT n_reference EQUAL expected)
    message(FATAL_ERROR "FAIL: ${n_example} and ${n_reference} iterations "
        "logged, expected ${expected}")
endif()

foreach(line RANGE ${ITERATIONS})
    list(GET example_lines ${line} example_values)
    list(GET reference_lines ${line} reference_values)
    string(REPLACE "," ";" example_values "${example_values}")
    string(REPLACE "," ";" reference_values "${reference_values}")
    list(TRANSFORM example_values STRIP)
    list(TRANSFORM reference_values STRIP)
    list(LENGTH example_values n_values)
    list(LENGTH reference_values n_reference_values)
    if (NOT n_values EQUAL n_columns OR
        NOT n_reference_values EQUAL n_reference_columns)
        message(FATAL_ERROR "FAIL: line ${line} logs ${n_values} and "
            "${n_reference_values} values, for ${n_columns} and "
            "${n_reference_columns} columns")
    endif()

    foreach(column RANGE 1 ${n_columns})
        math(EXPR column "${column} - 1")
        list(GET example_header ${column} name)
        if (name STREQUAL "User volume")
            set(reference_name "Volume constraint")
        else()
            set(reference_name "${name}")
        endif()
        list(FIND reference_header "${reference_name}" reference_column)
        list(GET example_values ${column} value)
        list(GET reference_values ${reference_column} reference_value)
        if (NOT value STREQUAL reference_value)
            message(FATAL_ERROR "FAIL: ${name} is ${value} on line ${line}, "
                "but ${reference_name} is ${reference_value}")
        endif()
    endforeach()
endforeach()

message(STATUS "PASS: ${n_files} files, and ${expected} logged iterations "
    "of ${n_columns} columns, identical")
