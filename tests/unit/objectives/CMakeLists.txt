# Define the CTests for objective time windows
set(CMAKE_FOLDER "Tests/Unit/Objectives")

# Provide a list of .case files
set(test_list
    "time_window_run_length.case"
    "time_window_equivalence.case"
)

# Steady problems carrying a `steady` simulation component, run by their own
# driver since the time-window one only takes unsteady problems
set(steady_test_list
    "steady_scalar_unconverged.case"
    "steady_scalar_unconverged_simtime.case"
)

# Path to the common driver source
set(OBJECTIVES_DRIVER ${CMAKE_CURRENT_SOURCE_DIR}/time_window_tester.f90)
set(STEADY_DRIVER ${CMAKE_CURRENT_SOURCE_DIR}/steady_tester.f90)

# pFUnit source for the run-length check, which reuses
# `time_window_run_length.case`
set(STEP_COUNT_TEST step_count.pf)
set(STEP_COUNT_CASE "time_window_run_length.case")

# ============================================================================ #
# Use a private .mod folder to avoid clashes with other test targets
set(LOCAL_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)
set(CMAKE_Fortran_MODULE_DIRECTORY ${LOCAL_MOD_DIR} CACHE PATH
    "Fortran module directory" FORCE)

# ============================================================================ #
# Preparation target
add_custom_target(objectives_test_prepare
    COMMENT "Preparing objective time-window test files"
)

# ============================================================================ #
# Neko environment
set(neko_PATH "${neko_PREFIX}/bin:$ENV{PATH}")
string(REPLACE ";" ":"
    neko_LD_LIBRARY_PATH "${neko_LIBRARY_DIRS}:$ENV{LD_LIBRARY_PATH}"
)

# Mesh generation
add_custom_target(
    objectives_prepare_script
    COMMENT "Copying and executing the objective test prepare script"
    SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/prepare.sh
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/prepare.sh
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/prepare.sh
        ${CMAKE_CURRENT_BINARY_DIR}/prepare.sh
    COMMAND ${CMAKE_COMMAND} -E env
        LD_LIBRARY_PATH="${neko_LD_LIBRARY_PATH}" PATH="${neko_PATH}"
        ./prepare.sh -N6 > ${CMAKE_CURRENT_BINARY_DIR}/prepare.log
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_dependencies(objectives_test_prepare objectives_prepare_script)

# ============================================================================ #
# The user module carrying the inflow every case here uses. It is built once
# and linked into both drivers; compiling it into each would have the two
# targets race on the same .mod file.
add_library(objectives_user_obj OBJECT EXCLUDE_FROM_ALL
    ${CMAKE_CURRENT_SOURCE_DIR}/objectives_user.f90
)
target_link_libraries(objectives_user_obj PRIVATE Neko-TOP::neko-top)

# The check of the time transpose in effect, shared by the two adjoint step
# tests below, built once for the same reason.
add_library(time_transpose_check_obj OBJECT EXCLUDE_FROM_ALL
    ${CMAKE_CURRENT_SOURCE_DIR}/time_transpose_check.f90
)
target_link_libraries(time_transpose_check_obj PRIVATE Neko-TOP::neko-top)

# ============================================================================ #
# Build the time-window driver executable
add_executable(time_window_tester_bin EXCLUDE_FROM_ALL ${OBJECTIVES_DRIVER})
target_link_libraries(time_window_tester_bin
    PRIVATE objectives_user_obj Neko-TOP::neko-top
)
target_include_directories(time_window_tester_bin PRIVATE ${LOCAL_MOD_DIR})
add_dependencies(Unit time_window_tester_bin)

# Build the steady driver executable
add_executable(steady_tester_bin EXCLUDE_FROM_ALL ${STEADY_DRIVER})
target_link_libraries(steady_tester_bin
    PRIVATE objectives_user_obj Neko-TOP::neko-top
)
target_include_directories(steady_tester_bin PRIVATE ${LOCAL_MOD_DIR})
add_dependencies(Unit steady_tester_bin)

add_pfunit_ctest(end_time_step_count
    TEST_SOURCES ${STEP_COUNT_TEST}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES objectives_user_obj Neko-TOP::neko-top
    MAX_PES 1
)
target_include_directories(end_time_step_count PRIVATE ${LOCAL_MOD_DIR})
add_dependencies(Unit end_time_step_count)
add_dependencies(end_time_step_count objectives_test_prepare)

# The adjoint must sample the steps the forward run sampled, also for a run
# that does not start at zero. It reuses `time_window_run_length.case` too.
add_pfunit_ctest(adjoint_sample_steps
    TEST_SOURCES adjoint_sample_steps.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES objectives_user_obj time_transpose_check_obj
        Neko-TOP::neko-top
    MAX_PES 1
)
target_include_directories(adjoint_sample_steps PRIVATE ${LOCAL_MOD_DIR})
add_dependencies(Unit adjoint_sample_steps)
add_dependencies(adjoint_sample_steps objectives_test_prepare)

# The adjoint must take its steps at the time of the forward run, also for a
# run that does not start at zero. It reuses `time_window_run_length.case`
# too.
add_pfunit_ctest(adjoint_step_time
    TEST_SOURCES adjoint_step_time.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES objectives_user_obj time_transpose_check_obj
        Neko-TOP::neko-top
    MAX_PES 1
)
target_include_directories(adjoint_step_time PRIVATE ${LOCAL_MOD_DIR})
add_dependencies(Unit adjoint_step_time)
add_dependencies(adjoint_step_time objectives_test_prepare)

# Disable treating pFUnit's generated variables as unused.
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(end_time_step_count PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
    target_compile_options(adjoint_sample_steps PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
    target_compile_options(adjoint_step_time PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# Lifecycle of the objectives that add an adjoint forcing and continue their
# weight. An objective initialised a second time must leave one forcing and
# one registration of its weight, and a freed one must leave neither.
add_custom_target(
    objective_lifecycle_case_file
    COMMENT "Copying case file objective_lifecycle.case to the test directory"
    SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/objective_lifecycle.case
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/objective_lifecycle.case
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/objective_lifecycle.case
        ${CMAKE_CURRENT_BINARY_DIR}/objective_lifecycle.case
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_dependencies(objectives_test_prepare objective_lifecycle_case_file)

foreach(lifecycle_test
        objective_weight_continuation objective_forcing_lifecycle)
    add_pfunit_ctest(${lifecycle_test}
        TEST_SOURCES ${lifecycle_test}.pf
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LINK_LIBRARIES objectives_user_obj Neko-TOP::neko-top
        MAX_PES 1
    )
    target_include_directories(${lifecycle_test} PRIVATE ${LOCAL_MOD_DIR})
    add_dependencies(Unit ${lifecycle_test})
    add_dependencies(${lifecycle_test} objectives_test_prepare)

    # Disable treating pFUnit's generated variables as unused.
    if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(${lifecycle_test} PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
        )
    endif()

    set_tests_properties(${lifecycle_test}
        PROPERTIES
            LABELS "objectives;unit"
            ENVIRONMENT
                "NEKO_LOG_FILE=${lifecycle_test}_neko.log;\
NEKO_TOP_LOG_FILE=${lifecycle_test}_neko-top.log"
            TIMEOUT 120
    )
endforeach()

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules CACHE PATH
    "Fortran module directory" FORCE)

# ============================================================================ #
# Loop over all case files and create tests
foreach(case_file ${test_list} ${steady_test_list})
    get_filename_component(case_name ${case_file} NAME_WE)

    add_custom_target(
        ${case_name}_case_file
        COMMENT "Copying case file ${case_file} to the test directory"
        SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/${case_file}
        BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/${case_file}
        COMMAND
            ${CMAKE_COMMAND} -E copy_if_different
            ${CMAKE_CURRENT_SOURCE_DIR}/${case_file}
            ${CMAKE_CURRENT_BINARY_DIR}/${case_file}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    add_dependencies(objectives_test_prepare ${case_name}_case_file)

    if (case_file IN_LIST steady_test_list)
        set(driver steady_tester_bin)
    else()
        set(driver time_window_tester_bin)
    endif()
    add_test(NAME ${case_name}
        COMMAND $<TARGET_FILE:${driver}> ${case_file}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(${case_name}
        PROPERTIES
            LABELS "objectives;unit"
            ENVIRONMENT
                "NEKO_LOG_FILE=${case_name}_neko.log;\
NEKO_TOP_LOG_FILE=${case_name}_neko-top.log"
            TIMEOUT 300
    )
endforeach()

# ============================================================================ #
# Check what the `steady` component reported about the scalar, from the log a
# case's test wrote. The fixture runs that test first.
function(add_steady_log_check case_name frozen at_end converged end_time)
    add_test(NAME ${case_name}_steady_log
        COMMAND ${CMAKE_COMMAND}
            -DLOG_FILE=${CMAKE_CURRENT_BINARY_DIR}/${case_name}_neko.log
            -DFROZEN=${frozen} -DAT_END=${at_end} -DCONVERGED=${converged}
            -DEND_TIME=${end_time}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_log.cmake
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(${case_name} PROPERTIES
        FIXTURES_SETUP ${case_name}_log
    )
    set_tests_properties(${case_name}_steady_log PROPERTIES
        FIXTURES_REQUIRED ${case_name}_log
        LABELS "objectives;unit"
    )
endfunction()

# Each case is a steady problem and runs once. It stops with the scalar
# unconverged, so the run warns once at the freeze and once at its end, and
# never reports the scalar converged. The last argument is the time of the
# component's last check, which the end-of-run report must carry. It is the
# final step under `tsteps` control, and under `simulationtime` the last
# scheduled time before the end: 2.4, as 2.5 lies past `end_time = 2.495`.
add_steady_log_check(steady_scalar_unconverged 1 1 0 1.50000E+00)
add_steady_log_check(steady_scalar_unconverged_simtime 1 1 0 2.40000E+00)

# ============================================================================ #
# Output file check: two `steady` components that name their files write one
# each, and one that names none writes the default `steady_state_data.csv`.
# The case runs on the plain Neko-TOP driver, in a directory of its own, since
# the other `steady` cases here write the default file too. It takes six steps.
add_executable(plain_neko_bin EXCLUDE_FROM_ALL
    ${Neko-TOP_SOURCE_DIR}/sources/drivers/neko.f90
)
target_link_libraries(plain_neko_bin PRIVATE Neko-TOP::neko-top)
add_dependencies(Unit plain_neko_bin)

set(STEADY_OUTPUT_DIR ${CMAKE_CURRENT_BINARY_DIR}/steady_output_filename)
file(MAKE_DIRECTORY ${STEADY_OUTPUT_DIR})

add_test(NAME steady_output_filename
    COMMAND ${CMAKE_COMMAND}
        -DDRIVER=$<TARGET_FILE:plain_neko_bin>
        -DCASE_FILE=${CMAKE_CURRENT_SOURCE_DIR}/steady_output_filename.case
        -DSTEPS=6
        -P ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_output_filename.cmake
    WORKING_DIRECTORY ${STEADY_OUTPUT_DIR}
)
set_tests_properties(steady_output_filename PROPERTIES
    LABELS "objectives;unit"
    ENVIRONMENT
        "NEKO_LOG_FILE=steady_output_filename_neko.log;\
NEKO_TOP_LOG_FILE=steady_output_filename_neko-top.log"
    TIMEOUT 120
)

# ============================================================================ #
# Run-length check: a run whose end_time lies on a step boundary must stop
# there, on the steady and the unsteady path alike. The case file is copied
# by the loop above.
set_tests_properties(end_time_step_count
    PROPERTIES
        LABELS "objectives;unit"
        ENVIRONMENT
            "NEKO_LOG_FILE=end_time_step_count_neko.log;\
NEKO_TOP_LOG_FILE=end_time_step_count_neko-top.log"
        TIMEOUT 300
)

set_tests_properties(adjoint_sample_steps
    PROPERTIES
        LABELS "objectives;unit"
        ENVIRONMENT
            "NEKO_LOG_FILE=adjoint_sample_steps_neko.log;\
NEKO_TOP_LOG_FILE=adjoint_sample_steps_neko-top.log;TIME_TRANSPOSE=exact"
        TIMEOUT 300
)

set_tests_properties(adjoint_step_time
    PROPERTIES
        LABELS "objectives;unit"
        ENVIRONMENT
            "NEKO_LOG_FILE=adjoint_step_time_neko.log;\
NEKO_TOP_LOG_FILE=adjoint_step_time_neko-top.log;TIME_TRANSPOSE=exact"
        TIMEOUT 300
)

# ============================================================================ #
# The same two tests with the adjoint replaying the time scheme in reverse,
# `case.adjoint_fluid.time_transpose` set to "reverse", which samples a
# forward state before the adjoint step over the forward step that reached
# it, where the default exact transpose samples it after that step. They run
# the same binaries on a copy of the case in a directory of their own, and
# TIME_TRANSPOSE tells each run which transpose it must find in effect.
set(reverse_dir ${CMAKE_CURRENT_BINARY_DIR}/time_transpose_reverse)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    ${CMAKE_CURRENT_SOURCE_DIR}/time_window_run_length.case)
file(READ ${CMAKE_CURRENT_SOURCE_DIR}/time_window_run_length.case
    reverse_case)
foreach(edit "\"box.nmsh\"" "\"adjoint_fluid\": {")
    string(FIND "${reverse_case}" "${edit}" found)
    if (found EQUAL -1)
        message(FATAL_ERROR "'${edit}' is not in time_window_run_length.case")
    endif()
endforeach()
string(FIND "${reverse_case}" "\"time_transpose\"" found)
if (NOT found EQUAL -1)
    message(FATAL_ERROR
        "time_window_run_length.case already sets time_transpose")
endif()
string(REPLACE "\"box.nmsh\"" "\"../box.nmsh\"" reverse_case
    "${reverse_case}")
string(REPLACE "\"adjoint_fluid\": {"
    "\"adjoint_fluid\": {\n            \"time_transpose\": \"reverse\","
    reverse_case "${reverse_case}")
file(MAKE_DIRECTORY ${reverse_dir})
file(WRITE ${reverse_dir}/time_window_run_length.case "${reverse_case}")

foreach(test_name adjoint_sample_steps adjoint_step_time)
    add_test(NAME ${test_name}_reverse
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
            $<TARGET_FILE:${test_name}> --verbose
        WORKING_DIRECTORY ${reverse_dir}
    )
    set_tests_properties(${test_name}_reverse
        PROPERTIES
            LABELS "objectives;unit"
            ENVIRONMENT
                "NEKO_LOG_FILE=${test_name}_neko.log;\
NEKO_TOP_LOG_FILE=${test_name}_neko-top.log;TIME_TRANSPOSE=reverse"
            FAIL_REGULAR_EXPRESSION
                "Encountered 1 or more failures/errors during testing"
            TIMEOUT 300
    )
endforeach()

# ============================================================================ #
# Final dependencies
add_dependencies(Unit objectives_test_prepare)
