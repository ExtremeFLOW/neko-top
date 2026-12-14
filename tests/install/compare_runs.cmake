# Compare a run of a case with the user_volume constraint of
# examples/borrvall-petersson_validation with one of the same case with the
# built-in volume constraint, as check_installed_example.cmake does, which
# includes this file. It can also be run on its own:
#
#   cmake -DRUN_USER=<dir> -DRUN_BUILTIN=<dir> -DITERATIONS=<n> \
#         -P compare_runs.cmake
#
# Both runs must write the same field files, and every one of them and
# steady_state_data.csv must be identical, byte for byte, in the two runs.
# optimization_data.csv must log every iteration, with the columns of the
# run with the built-in constraint but for those of the volume constraint,
# logged as `User volume` in place of `Volume constraint` and without
# `Volume constraint.volume`, and the same values in every column.

if (DEFINED RUN_USER)
    set(run_user ${RUN_USER})
    set(run_builtin ${RUN_BUILTIN})
endif()

file(GLOB builtin_files RELATIVE ${run_builtin}
    ${run_builtin}/*.f[0-9][0-9][0-9][0-9][0-9]
    ${run_builtin}/steady_state_data.csv)
file(GLOB user_files RELATIVE ${run_user}
    ${run_user}/*.f[0-9][0-9][0-9][0-9][0-9]
    ${run_user}/steady_state_data.csv)
list(LENGTH builtin_files n_files)
if (n_files EQUAL 0)
    message(FATAL_ERROR "FAIL: the run with the built-in constraint wrote "
        "no field files")
endif()
if (NOT user_files STREQUAL builtin_files)
    message(FATAL_ERROR "FAIL: the run with user_volume wrote the files "
        "${user_files}, the one with the built-in constraint "
        "${builtin_files}")
endif()
foreach(file IN LISTS builtin_files)
    execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files
        ${run_builtin}/${file} ${run_user}/${file}
        RESULT_VARIABLE differ)
    if (differ)
        message(FATAL_ERROR "FAIL: ${file} of the two runs differs")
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

read_log(${run_user} user_header user_lines)
read_log(${run_builtin} builtin_header builtin_lines)

# The header of the run with the built-in constraint, with the columns of
# the volume constraint as the user one logs them
set(expected_header "${builtin_header}")
list(REMOVE_ITEM expected_header "Volume constraint.volume")
list(TRANSFORM expected_header REPLACE "^Volume constraint$" "User volume")
if (NOT user_header STREQUAL expected_header)
    message(FATAL_ERROR "FAIL: the run with user_volume logs the columns "
        "${user_header}, expected ${expected_header}")
endif()
list(LENGTH user_header n_columns)
list(LENGTH builtin_header n_builtin_columns)

list(LENGTH user_lines n_user)
list(LENGTH builtin_lines n_builtin)
math(EXPR expected "${ITERATIONS} + 1")
if (NOT n_user EQUAL expected OR NOT n_builtin EQUAL expected)
    message(FATAL_ERROR "FAIL: ${n_user} and ${n_builtin} iterations "
        "logged, expected ${expected}")
endif()

foreach(line RANGE ${ITERATIONS})
    list(GET user_lines ${line} user_values)
    list(GET builtin_lines ${line} builtin_values)
    string(REPLACE "," ";" user_values "${user_values}")
    string(REPLACE "," ";" builtin_values "${builtin_values}")
    list(TRANSFORM user_values STRIP)
    list(TRANSFORM builtin_values STRIP)
    list(LENGTH user_values n_values)
    list(LENGTH builtin_values n_builtin_values)
    if (NOT n_values EQUAL n_columns OR
        NOT n_builtin_values EQUAL n_builtin_columns)
        message(FATAL_ERROR "FAIL: line ${line} logs ${n_values} and "
            "${n_builtin_values} values, for ${n_columns} and "
            "${n_builtin_columns} columns")
    endif()

    foreach(column RANGE 1 ${n_columns})
        math(EXPR column "${column} - 1")
        list(GET user_header ${column} name)
        if (name STREQUAL "User volume")
            set(builtin_name "Volume constraint")
        else()
            set(builtin_name "${name}")
        endif()
        list(FIND builtin_header "${builtin_name}" builtin_column)
        list(GET user_values ${column} value)
        list(GET builtin_values ${builtin_column} builtin_value)
        if (NOT value STREQUAL builtin_value)
            message(FATAL_ERROR "FAIL: ${name} is ${value} on line ${line}, "
                "but ${builtin_name} is ${builtin_value}")
        endif()
    endforeach()
endforeach()

message(STATUS "PASS: ${n_files} files, and ${expected} logged iterations "
    "of ${n_columns} columns, identical")
