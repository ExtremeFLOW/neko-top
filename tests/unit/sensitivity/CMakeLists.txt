# Define the CTest for sensitivity
set(CMAKE_FOLDER "Tests/Unit/Sensitivity")

# Provide a list of .case files
set(test_list
    "volume.case"
    "volume_filtered.case"
    "viscous_dissipation.case"
    "viscous_dissipation_continuation.case"
    "brinkman_dissipation_window.case"
    "brinkman_dissipation.case"
    "viscous_dissipation_masked.case"
    "brinkman_dissipation_continuation.case"
    "viscous_dissipation_variable_dt.case"
    "viscous_dissipation_variable_dt_weighted.case"
    "unsteady_viscous_dissipation_masked.case"
    "variable_timestep_without_timestep.case"
    "unsteady_brinkman_dissipation.case"
    "unsteady_brinkman_dissipation_masked.case"
    "unsteady_brinkman_dissipation_window.case"
    "unsteady_brinkman_dissipation_window_end.case"
    "constants_lookup.case"
    "unsteady_scalar_mixing_no_dealias.case"
    "unsteady_scalar_mixing_no_dealias_order3.case"
    "unsteady_scalar_mixing_levels.case"
)

# Path to the common driver source
set(SENSITIVITY_DRIVER ${CMAKE_CURRENT_SOURCE_DIR}/problem_tester.f90)

# ============================================================================ #
# Use a private .mod folder to avoid clashes with regression targets
set(LOCAL_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)
set(CMAKE_Fortran_MODULE_DIRECTORY ${LOCAL_MOD_DIR} CACHE PATH
    "Fortran module directory" FORCE)

# ============================================================================ #
# Preparation target
add_custom_target(sensitivity_test_prepare
    COMMENT "Preparing sensitivity test files"
)

# ============================================================================ #
# Neko environment
set(neko_PATH "${neko_PREFIX}/bin:$ENV{PATH}")
string(REPLACE ";" ":"
    neko_LD_LIBRARY_PATH "${neko_LIBRARY_DIRS}:$ENV{LD_LIBRARY_PATH}"
)

# Prepare script (if exists)
add_custom_target(
    sensitivity_prepare_script
    COMMENT "Copying and execute prepare script"
    SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/prepare.sh
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/prepare.sh
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/prepare.sh
        ${CMAKE_CURRENT_BINARY_DIR}/prepare.sh
    COMMAND ${CMAKE_COMMAND} -E env
        LD_LIBRARY_PATH="${neko_LD_LIBRARY_PATH}" PATH="${neko_PATH}"
        ./prepare.sh -N8 > ${CMAKE_CURRENT_BINARY_DIR}/prepare.log
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_dependencies(sensitivity_test_prepare sensitivity_prepare_script)

# ============================================================================ #
# Build the single driver executable
add_executable(problem_tester_sensitivity_bin EXCLUDE_FROM_ALL
    # fd_criterion and fd_directions are listed first: sensitivity uses
    # them, and the Fortran modules they define have to exist by then.
    ${SHARED_TEST_SOURCES}/fd_criterion.f90
    ${SHARED_TEST_SOURCES}/fd_directions.f90
    ${SHARED_TEST_SOURCES}/sensitivity.f90
    ${SENSITIVITY_DRIVER}
)
target_link_libraries(problem_tester_sensitivity_bin
    PRIVATE Neko-TOP::neko-top
)
target_include_directories(problem_tester_sensitivity_bin
    PRIVATE ${LOCAL_MOD_DIR})
add_dependencies(Unit problem_tester_sensitivity_bin)

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules CACHE PATH
    "Fortran module directory" FORCE)

# ============================================================================ #
# Loop over all case files and create tests. The time limit is set outside the
# loop because the two-rank test after it uses the same one.
set(sensitivity_case_timeout 300)
foreach(case_file ${test_list})
    # Get the case name without extension
    get_filename_component(case_name ${case_file} NAME_WE)

    # Copy case file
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
    add_dependencies(sensitivity_test_prepare ${case_name}_case_file)

    # Add test for this case
    add_test(NAME ${case_name}_sensitivity
        COMMAND $<TARGET_FILE:problem_tester_sensitivity_bin> ${case_file}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(${case_name}_sensitivity
        PROPERTIES
            LABELS "sensitivity;unit"
            ENVIRONMENT
                "NEKO_LOG_FILE=${case_name}_neko.log;\
NEKO_TOP_LOG_FILE=${case_name}_neko-top.log"
            TIMEOUT ${sensitivity_case_timeout}
    )
endforeach()

# ============================================================================ #
# Guards against case.time.variable_timestep on an unsteady problem: the
# unsteady adjoint's checkpoint-based state recovery replays the forward
# states one step at a time and assumes every step had the same dt (see
# simulation.f90), which a variable timestep breaks. Two case files exercise
# this, with and without an explicit "timestep" (the latter confirms the
# check fires on `case.time.variable_timestep` alone, before anything about
# a missing "timestep" could matter). Both are expected to fail the run with
# a specific error; PASS_REGULAR_EXPRESSION makes that the test's actual
# pass condition instead of the process exit code, so an unrelated crash is
# not mistaken for the guard firing.
set(variable_dt_unsteady_guards
    "unsteady_variable_timestep.case"
    "unsteady_variable_timestep_without_timestep.case"
)
foreach(case_file ${variable_dt_unsteady_guards})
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
    add_dependencies(sensitivity_test_prepare ${case_name}_case_file)

    add_test(NAME ${case_name}_sensitivity
        COMMAND $<TARGET_FILE:problem_tester_sensitivity_bin> ${case_file}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(${case_name}_sensitivity
        PROPERTIES
            LABELS "sensitivity;unit"
            ENVIRONMENT
                "NEKO_LOG_FILE=${case_name}_neko.log;\
NEKO_TOP_LOG_FILE=${case_name}_neko-top.log"
            PASS_REGULAR_EXPRESSION
                "case\\.time\\.variable_timestep is not supported for unsteady problems"
            TIMEOUT 300
    )
endforeach()

# ============================================================================ #
# Guard against the `steady` simulation component on an unsteady problem. The
# component drives a steady problem to convergence and freezes the fluid
# there, which is the opposite of an unsteady problem, so the run must stop
# at setup with a specific error. PASS_REGULAR_EXPRESSION makes that error the
# test's pass condition instead of the process exit code, so an unrelated
# crash is not mistaken for the guard firing.
set(case_name "unsteady_steady_component")
add_custom_target(
    ${case_name}_case_file
    COMMENT "Copying case file ${case_name}.case to the test directory"
    SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/${case_name}.case
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case
        ${CMAKE_CURRENT_BINARY_DIR}/${case_name}.case
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_dependencies(sensitivity_test_prepare ${case_name}_case_file)

add_test(NAME ${case_name}_sensitivity
    COMMAND $<TARGET_FILE:problem_tester_sensitivity_bin> ${case_name}.case
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(${case_name}_sensitivity
    PROPERTIES
        LABELS "sensitivity;unit"
        ENVIRONMENT
            "NEKO_LOG_FILE=${case_name}_neko.log;\
NEKO_TOP_LOG_FILE=${case_name}_neko-top.log"
        PASS_REGULAR_EXPRESSION
            "The steady simulation component is not supported for unsteady problems"
        TIMEOUT 300
)

# ============================================================================ #
# The finite-difference check must stop, not pass, when the computed
# sensitivity is identically zero. This case's objective window starts after
# the run ends, so its adjoint is never forced, and the check would otherwise
# compare a finite difference of zero with a sensitivity of zero. The test
# passes only if the run stops with the guard's message.
set(case_name "unsteady_brinkman_dissipation_window_after_run")
add_custom_target(
    ${case_name}_case_file
    COMMENT "Copying case file ${case_name}.case to the test directory"
    SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/${case_name}.case
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case
        ${CMAKE_CURRENT_BINARY_DIR}/${case_name}.case
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_dependencies(sensitivity_test_prepare ${case_name}_case_file)

add_test(NAME ${case_name}_rejected
    COMMAND $<TARGET_FILE:problem_tester_sensitivity_bin> ${case_name}.case
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(${case_name}_rejected
    PROPERTIES
        LABELS "sensitivity;unit"
        ENVIRONMENT
            "NEKO_LOG_FILE=${case_name}_neko.log;\
NEKO_TOP_LOG_FILE=${case_name}_neko-top.log"
        PASS_REGULAR_EXPRESSION "The computed sensitivity is identically zero"
        TIMEOUT 300
)

# ============================================================================ #
# Tests that run a case under a changed setting and pass only on the message
# the run must stop with; a crash does not match. Each runs a renamed copy of
# its case in a directory of its own, with its own checkpoint path, so that
# under a parallel ctest it shares no file with the genuine test of the same
# case, and its rows go to a CSV of their own.
#
# fd_message_test(<test> <source case> <env> <pass regex> [<from> <to>]...)
# writes <test>/<test>.case from <source case> with each <from> replaced by
# its <to>, and fails the configuration if a <from> is not in the case. <env>
# is a list of VAR=value, empty for none.
function(fd_message_test test_name source env regex)
    set(test_dir ${CMAKE_CURRENT_BINARY_DIR}/${test_name})
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
        ${CMAKE_CURRENT_SOURCE_DIR}/${source}.case)
    file(READ ${CMAKE_CURRENT_SOURCE_DIR}/${source}.case case_text)
    string(REPLACE "\"box.nmsh\"" "\"../box.nmsh\"" case_text "${case_text}")
    string(REPLACE "checkpoints_${source}/" "checkpoints_${test_name}/"
        case_text "${case_text}")
    # Quoted, so that an empty <to> is kept as an element.
    set(edits "${ARGN}")
    while(edits)
        list(POP_FRONT edits from to)
        string(FIND "${case_text}" "${from}" found)
        if (found EQUAL -1)
            message(FATAL_ERROR "${test_name}: '${from}' is not in ${source}")
        endif()
        string(REPLACE "${from}" "${to}" case_text "${case_text}")
    endwhile()
    file(MAKE_DIRECTORY ${test_dir})
    file(WRITE ${test_dir}/${test_name}.case "${case_text}")

    add_test(NAME ${test_name}
        COMMAND ${CMAKE_COMMAND} -E env ${env}
            $<TARGET_FILE:problem_tester_sensitivity_bin> ${test_name}.case
        WORKING_DIRECTORY ${test_dir}
    )
    set_tests_properties(${test_name}
        PROPERTIES
            LABELS "sensitivity;unit"
            ENVIRONMENT
                "NEKO_LOG_FILE=${test_name}_neko.log;\
NEKO_TOP_LOG_FILE=${test_name}_neko-top.log"
            PASS_REGULAR_EXPRESSION "${regex}"
            TIMEOUT 300
    )
endfunction()

# ============================================================================ #
# The finite-difference check must fail on a wrong gradient. The test-only
# hook NEKO_TOP_FD_INJECT adds an error to the sensitivity after the
# directions are built, sized to three times the bound on the direction it is
# aimed at, and the log prints how far it moved each pairing (see
# fd_apply_injection in tests/shared/sensitivity.f90). Each test asserts only
# the failure of the direction the error is aimed at, except the strict one at
# the end. The masked case's own errors are below 2e-5 against its bound of
# 1e-4, so an injected 3e-4 stands out.
set(inject_source "unsteady_brinkman_dissipation_masked")

# scale: the sensitivity times 1 + 3 tol. gradient and local see the error at
# full size; void and solid fail too on this case, but are not asserted.
fd_message_test(${inject_source}_inject_scale_rejected ${inject_source}
    "NEKO_TOP_FD_INJECT=scale"
    "FAILED on direction gradient.*FAILED on direction local")

# local: the sensitivity of the local node alone times 1 + 3 tol_local. A
# single node is a negligible part of the gradient pairing, so gradient stays
# green; void or solid, whichever side the node is on, moves by up to 3 tol
# and may fail as well.
fd_message_test(${inject_source}_inject_local_rejected ${inject_source}
    "NEKO_TOP_FD_INJECT=local"
    "FAILED on direction local")

# orthogonal: an error along void inside the design domain, where the
# sensitivity is non-zero, with its components along gradient and local
# removed. The pairings of gradient and local do not change, so both must
# stay green: this is the error that only a direction other than the gradient
# can catch, and a gradient or local failure would mean the components were
# not removed. solid moves only through the removed gradient component.
fd_message_test(${inject_source}_inject_orthogonal_rejected ${inject_source}
    "NEKO_TOP_FD_INJECT=orthogonal"
    "FAILED on direction void")
set_tests_properties(${inject_source}_inject_orthogonal_rejected
    PROPERTIES
        FAIL_REGULAR_EXPRESSION "FAILED on direction (gradient|local)"
)

# exterior: an error along void where the mask makes the sensitivity zero.
# gradient is zero there, local is the node of the largest sensitivity and
# solid is on the other side of the design, so only void sees it.
fd_message_test(${inject_source}_inject_exterior_rejected ${inject_source}
    "NEKO_TOP_FD_INJECT=exterior"
    "FAILED on direction void")

# The same exterior error on a strict case: the strict verdict must fail on
# void, and on void alone, since no other direction moves those nodes.
fd_message_test(volume_inject_exterior_rejected volume
    "NEKO_TOP_FD_INJECT=exterior"
    "FAILED on direction void")
set_tests_properties(volume_inject_exterior_rejected
    PROPERTIES
        FAIL_REGULAR_EXPRESSION "FAILED on direction (solid|gradient|local)"
)

# ============================================================================ #
# Settings the check must refuse, each before the first perturbed solve. The
# first group stops while the settings are read, before the simulation is set
# up, so each takes about a second.
set(error_source "unsteady_brinkman_dissipation_masked")
set(error_tolerance "\"fd_test_tolerance\": 1.0e-4,")

fd_message_test(fd_removed_key_rejected ${error_source} ""
    "optimization\\.fd_test_central_difference is no longer supported"
    "${error_tolerance}"
    "\"fd_test_central_difference\": true, ${error_tolerance}")
fd_message_test(fd_removed_environment_rejected ${error_source}
    "NEKO_TOP_FD_PROBE_INDEX=3"
    "NEKO_TOP_FD_PROBE_INDEX is no longer supported")
fd_message_test(fd_missing_tolerance_rejected ${error_source} ""
    "optimization\\.fd_test_tolerance is missing"
    "${error_tolerance}" "")
fd_message_test(fd_step_above_half_rejected ${error_source}
    "NEKO_TOP_FD_PERTURBATIONS=0.6,1e-1"
    "a step is larger than 0\\.5")
fd_message_test(fd_step_not_positive_rejected ${error_source}
    "NEKO_TOP_FD_GLOBAL_PERTURBATIONS=1e-2,0"
    "every step must be a positive magnitude")
fd_message_test(fd_step_ratio_rejected ${error_source}
    "NEKO_TOP_FD_PERTURBATIONS=1e-2,9e-3"
    "two steps are closer than a ratio of 1\\.3")
fd_message_test(fd_unknown_direction_rejected ${error_source} ""
    "unknown direction \"sideways\""
    "${error_tolerance}"
    "\"fd_test_directions\": [\"void\", \"sideways\"], ${error_tolerance}")
fd_message_test(fd_repeated_direction_rejected ${error_source} ""
    "lists \"void\" twice"
    "${error_tolerance}"
    "\"fd_test_directions\": [\"void\", \"void\"], ${error_tolerance}")
fd_message_test(fd_no_direction_rejected ${error_source} ""
    "optimization\\.fd_test_directions is empty"
    "${error_tolerance}"
    "\"fd_test_directions\": [], ${error_tolerance}")

# volume is strict: a three-step global ladder leaves fewer than the two
# order ratios the criterion needs.
fd_message_test(fd_strict_ladder_too_short_rejected volume
    "NEKO_TOP_FD_GLOBAL_PERTURBATIONS=1e-2,1e-3,1e-4"
    "fd_test_global_perturbations is too short for the strict criterion")

# These two stop after the adjoint solve of the volume case, about four
# seconds: a design with no part above 0.5 gives solid nothing to move, and
# an injection the hook does not know is refused.
fd_message_test(fd_empty_support_rejected volume ""
    "The direction solid has an empty support"
    "\"zone_value\": 1.0," "\"zone_value\": 0.0,")
fd_message_test(fd_unknown_injection_rejected volume
    "NEKO_TOP_FD_INJECT=sideways"
    "NEKO_TOP_FD_INJECT = \"sideways\" is not a known injection")

# ============================================================================ #
# The strict_convergence key of the adjoint scalar. Each case caps the adjoint
# scalar solver at one iteration, so none of its solves converge. The topology
# optimisation driver, run for no optimiser iterations, solves the forward and
# the adjoint problem once. Without the key the run completes. With the key in
# the adjoint scalar's object, or in the primal scalar's object it falls back
# to, the run must stop at the first adjoint scalar solve.
add_executable(topopt_driver_bin EXCLUDE_FROM_ALL
    ${CMAKE_SOURCE_DIR}/sources/drivers/topopt.f90
)
target_link_libraries(topopt_driver_bin
    PRIVATE Neko-TOP::neko-top
)
add_dependencies(Unit topopt_driver_bin)

foreach(case_name
        adjoint_scalar_capped
        adjoint_scalar_capped_strict
        adjoint_scalar_capped_strict_primal)
    add_custom_target(
        ${case_name}_case_file
        COMMENT "Copying case file ${case_name}.case to the test directory"
        SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case
        BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/${case_name}.case
        COMMAND
            ${CMAKE_COMMAND} -E copy_if_different
            ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case
            ${CMAKE_CURRENT_BINARY_DIR}/${case_name}.case
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    add_dependencies(sensitivity_test_prepare ${case_name}_case_file)

    add_test(NAME ${case_name}
        COMMAND $<TARGET_FILE:topopt_driver_bin> ${case_name}.case
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(${case_name}
        PROPERTIES
            LABELS "sensitivity;unit"
            ENVIRONMENT
                "NEKO_LOG_FILE=${case_name}_neko.log;\
NEKO_TOP_LOG_FILE=${case_name}_neko-top.log"
            TIMEOUT 300
    )
endforeach()

# These pass only if the run stops with the error of a strict scalar solve.
set_tests_properties(
    adjoint_scalar_capped_strict adjoint_scalar_capped_strict_primal
    PROPERTIES
        PASS_REGULAR_EXPRESSION
        "ERROR: Scalar solver did not converge for Adjoint Scalar"
)

# ============================================================================ #
# Resetting the simulation before a forward run must keep the fluid and
# adjoint fluid `freeze` flags the case sets, and undo a freeze it does not.
set(case_name "freeze_reset")
add_executable(freeze_reset_tester_bin EXCLUDE_FROM_ALL
    ${CMAKE_CURRENT_SOURCE_DIR}/freeze_reset_tester.f90
)
target_link_libraries(freeze_reset_tester_bin
    PRIVATE Neko-TOP::neko-top
)
add_dependencies(Unit freeze_reset_tester_bin)

add_custom_target(
    ${case_name}_case_file
    COMMENT "Copying case file ${case_name}.case to the test directory"
    SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/${case_name}.case
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case
        ${CMAKE_CURRENT_BINARY_DIR}/${case_name}.case
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_dependencies(sensitivity_test_prepare ${case_name}_case_file)

# Each variant is a test name suffix, then the values the driver gives
# `case.fluid.freeze` and `case.adjoint_fluid.freeze`.
set(freeze_reset_variants
    "frozen:true:unset"
    "free:unset:unset"
    "adjoint_free:true:false"
)
foreach(variant ${freeze_reset_variants})
    string(REPLACE ":" ";" variant_args ${variant})
    list(GET variant_args 0 suffix)
    list(GET variant_args 1 fluid_freeze)
    list(GET variant_args 2 adjoint_freeze)

    add_test(NAME ${case_name}_${suffix}
        COMMAND $<TARGET_FILE:freeze_reset_tester_bin> ${case_name}.case
            ${fluid_freeze} ${adjoint_freeze}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(${case_name}_${suffix}
        PROPERTIES
            LABELS "sensitivity;unit"
            ENVIRONMENT
                "NEKO_LOG_FILE=${case_name}_${suffix}_neko.log;\
NEKO_TOP_LOG_FILE=${case_name}_${suffix}_neko-top.log"
            TIMEOUT 300
    )
endforeach()

# ============================================================================ #
# The adjoint requires a density uniform in space. A user routine that makes
# it vary must stop the run, at the setup, in the forward run or in the
# adjoint run, wherever it starts to vary; each phase is caught only by the
# check made there. A uniform density set by the same routine must not. The
# driver reuses freeze_reset.case and unsteady_brinkman_dissipation.case,
# which the sections above copy here, and sets the material properties
# itself.
add_executable(density_tester_bin EXCLUDE_FROM_ALL
    ${CMAKE_CURRENT_SOURCE_DIR}/density_tester_user.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/density_tester.f90
)
target_link_libraries(density_tester_bin
    PRIVATE Neko-TOP::neko-top
)
set_target_properties(density_tester_bin PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/density_modules
)
add_dependencies(Unit density_tester_bin)

# Each variant is the test name suffix, the phase the density varies in, the
# user routine that makes it vary, the run the driver takes (simulation_t or
# the problem of the unsteady case, as the optimizer runs it), then the
# message the run must stop with. PASS_REGULAR_EXPRESSION makes that message
# the pass condition, so an unrelated crash is not mistaken for the check
# firing. The driver prints a marker when it starts the forward and the
# adjoint run, and FAIL_REGULAR_EXPRESSION fails a test that got past the
# phase its density varies in: a later check stopping it does not count.
set(fluid_msg "The density of the fluid must be uniform in space")
set(adjoint_msg "The density of the adjoint fluid must be uniform in space")
set(density_variants
    "setup:setup:material_properties:simulation:${fluid_msg}"
    "forward:forward:material_properties:simulation:${fluid_msg}"
    "adjoint:adjoint:material_properties:simulation:${adjoint_msg}"
    "forward_initialize:forward:initialize:simulation:${fluid_msg}"
    "adjoint_initialize:adjoint:initialize:simulation:${fluid_msg}"
    "forward_preprocess:forward:preprocess:simulation:${fluid_msg}"
    "forward_problem:forward:material_properties:problem:${fluid_msg}"
    "forward_initialize_problem:forward:initialize:problem:${fluid_msg}"
    "adjoint_problem:adjoint:material_properties:problem:${adjoint_msg}"
)
foreach(variant ${density_variants})
    string(REPLACE ":" ";" variant_args ${variant})
    list(GET variant_args 0 test_suffix)
    list(GET variant_args 1 varying_phase)
    list(GET variant_args 2 varying_source)
    list(GET variant_args 3 driver)
    list(GET variant_args 4 expected_output)

    if (driver STREQUAL "problem")
        set(density_case unsteady_brinkman_dissipation.case)
    else()
        set(density_case freeze_reset.case)
    endif()

    add_test(NAME density_varying_${test_suffix}
        COMMAND $<TARGET_FILE:density_tester_bin> ${density_case}
            ${varying_phase} ${varying_source} ${driver}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(density_varying_${test_suffix}
        PROPERTIES
            LABELS "sensitivity;unit"
            ENVIRONMENT "NEKO_LOG_FILE=density_varying_${test_suffix}.log"
            PASS_REGULAR_EXPRESSION "${expected_output}"
            TIMEOUT 300
    )
    if (varying_phase STREQUAL "setup")
        set_tests_properties(density_varying_${test_suffix}
            PROPERTIES FAIL_REGULAR_EXPRESSION "Density tester: forward run"
        )
    elseif (varying_phase STREQUAL "forward")
        set_tests_properties(density_varying_${test_suffix}
            PROPERTIES FAIL_REGULAR_EXPRESSION "Density tester: adjoint run"
        )
    endif()
endforeach()

# A uniform density set by the routine must complete, with exit status 0,
# through either run, and so must a uniform density from the case file with
# a user hook set.
set(density_uniform_variants
    "none:material_properties:simulation"
    "none_preprocess:preprocess:simulation"
    "none_problem:material_properties:problem"
)
foreach(variant ${density_uniform_variants})
    string(REPLACE ":" ";" variant_args ${variant})
    list(GET variant_args 0 test_suffix)
    list(GET variant_args 1 varying_source)
    list(GET variant_args 2 driver)

    if (driver STREQUAL "problem")
        set(density_case unsteady_brinkman_dissipation.case)
    else()
        set(density_case freeze_reset.case)
    endif()

    add_test(NAME density_varying_${test_suffix}
        COMMAND $<TARGET_FILE:density_tester_bin> ${density_case} none
            ${varying_source} ${driver}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(density_varying_${test_suffix}
        PROPERTIES
            LABELS "sensitivity;unit"
            ENVIRONMENT "NEKO_LOG_FILE=density_varying_${test_suffix}.log"
            TIMEOUT 300
    )
endforeach()

# ============================================================================ #
# (rho, mu) -> (s rho, s mu) invariance of the adjoint sensitivity on a
# wall-bounded viscous-dissipation case with rho != 1. The finite-difference
# checks above cannot be relied on to see a wrong rho factor on the adjoint
# curl-curl load (at the single step the historical check asserted on, its
# bias was cancelled by the truncation error); this identity does not depend
# on the finite difference. Derivation and bounds are in
# check_scaling_invariance.py. It runs the driver three times and compares
# the analytic directional derivatives and the objective values of their
# FD_check CSV files, so it needs no new executable.
set(scaling_cases
    unsteady_viscous_dissipation_walls_scale_ref
    unsteady_viscous_dissipation_walls_scale_s
    unsteady_viscous_dissipation_walls_scale_control
)
set(scaling_sources
    ${CMAKE_CURRENT_SOURCE_DIR}/run_adjoint_scaling_invariance.sh
    ${CMAKE_CURRENT_SOURCE_DIR}/check_scaling_invariance.py
)
foreach(case_name ${scaling_cases})
    list(APPEND scaling_sources ${CMAKE_CURRENT_SOURCE_DIR}/${case_name}.case)
endforeach()
add_custom_target(adjoint_scaling_invariance_files SOURCES ${scaling_sources})

add_test(NAME adjoint_scaling_invariance_sensitivity
    COMMAND ${CMAKE_COMMAND} -E env
        PATH=${neko_PATH}
        LD_LIBRARY_PATH=${neko_LD_LIBRARY_PATH}
        bash ${CMAKE_CURRENT_SOURCE_DIR}/run_adjoint_scaling_invariance.sh
        $<TARGET_FILE:problem_tester_sensitivity_bin>
        ${CMAKE_CURRENT_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(adjoint_scaling_invariance_sensitivity PROPERTIES
    LABELS "sensitivity;unit"
    ENVIRONMENT "NEKO_LOG_FILE=adjoint_scaling_invariance.log"
    TIMEOUT 300
)

# ============================================================================ #
# Final dependencies
add_dependencies(Unit sensitivity_test_prepare)

# ============================================================================ #
# The unsteady sensitivity of a run restarted from a checkpoint file must be
# that of the same run from the start time, see unsteady_restart.pf. It runs
# unsteady_brinkman_dissipation.case, which the loop above copies here.
add_pfunit_ctest(unsteady_restart_sensitivity
    TEST_SOURCES unsteady_restart.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)

# Disable treating pFUnit's generated variables as unused.
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(unsteady_restart_sensitivity PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

set_tests_properties(unsteady_restart_sensitivity PROPERTIES
    LABELS "sensitivity;unit"
    ENVIRONMENT
        "NEKO_LOG_FILE=unsteady_restart_sensitivity_neko.log;\
NEKO_TOP_LOG_FILE=unsteady_restart_sensitivity_neko-top.log"
    TIMEOUT 300
)
add_dependencies(Unit unsteady_restart_sensitivity)
add_dependencies(unsteady_restart_sensitivity sensitivity_test_prepare)

# ============================================================================ #
# The numeric keys constants_lookup.case gives as the names of constants must
# read the values of those constants, and the case must compute what its
# literal twin computes, see constants_lookup.pf. The loop above copies the
# case here.
add_pfunit_ctest(constants_lookup_values
    TEST_SOURCES constants_lookup.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(constants_lookup_values PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

set_tests_properties(constants_lookup_values PROPERTIES
    LABELS "sensitivity;unit"
    ENVIRONMENT "NEKO_LOG_FILE=constants_lookup_values.log"
    TIMEOUT 300
)
add_dependencies(Unit constants_lookup_values)
add_dependencies(constants_lookup_values sensitivity_test_prepare)
