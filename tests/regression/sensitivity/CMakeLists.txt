# Define the CTest for sensitivity (regression suite)
set(CMAKE_FOLDER "Tests/Regression/Sensitivity")

# --------------------------------------------------------------------------- #
# Ensure the neko library module dir is found (from the main target)
get_target_property(NEKO_TOP_MOD_DIR neko-top Fortran_MODULE_DIRECTORY)

# --------------------------------------------------------------------------- #
# Preparation target: copies helper scripts into the binary dir
add_custom_target(reg_sensitivity_test_prepare ALL
    COMMENT "Preparing regression sensitivity test files"
)

# --------------------------------------------------------------------------- #
# Use a private .mod folder to avoid clashes with unit targets
set(LOCAL_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)
set(CMAKE_Fortran_MODULE_DIRECTORY ${LOCAL_MOD_DIR} CACHE PATH
    "Fortran module directory" FORCE)

# --------------------------------------------------------------------------- #
# Build the single driver executable for regression
add_executable(reg_problem_tester_sensitivity_bin
    ${CMAKE_CURRENT_SOURCE_DIR}/user.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/problem_tester.f90

    # Shared sensitivity modules. fd_criterion and fd_directions are listed
    # first: sensitivity uses them, and the Fortran modules they define have
    # to exist by then.
    ${SHARED_TEST_SOURCES}/fd_criterion.f90
    ${SHARED_TEST_SOURCES}/fd_directions.f90
    ${SHARED_TEST_SOURCES}/sensitivity.f90
)
target_link_libraries(reg_problem_tester_sensitivity_bin
    PRIVATE Neko-TOP::neko-top
)

# The driver must also see the regression .mod directory
target_include_directories(reg_problem_tester_sensitivity_bin
    PRIVATE ${LOCAL_MOD_DIR})

set_target_properties(reg_problem_tester_sensitivity_bin
    PROPERTIES
        FOLDER "Tests/Regression/Sensitivity"
        RUNTIME_OUTPUT_NAME "sensitivity_regression_driver"
        RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )

# Let the umbrella target trigger both build+prepare steps (if present)
add_dependencies(Regression reg_problem_tester_sensitivity_bin)

set(CMAKE_Fortran_MODULE_DIRECTORY ${NEKO_TOP_MOD_DIR} CACHE PATH
    "Fortran module directory" FORCE)

# --------------------------------------------------------------------------- #
# Register the regression sensitivity checks, split into two tiers.
#
# Each case compares the adjoint gradient with one-sided finite differences
# along up to four directions of the design (tests/shared/sensitivity.f90).
# Per target that takes the forward and adjoint solves at the baseline
# design, one forward solve per step of each direction and one restore
# solve: 3 + 4 + 3 x 3 = 16 with the default steps and all four directions,
# 3 + 4 + 3 = 10 with `gradient` and `local` only. The driver itself asserts
# the finite-difference errors against the case's tolerance, and
# run_sensitivity_regression_check.sh compares the rows of every direction
# with the recorded reference.
#
# - Fast tier: the unsteady cases, 5 timesteps per solve. They need no
#   opt-in.
# - Slow tier: the steady-state cases, 1000 timesteps per solve (10000 for
#   passive_scalar). They are not part of the default test budget and only
#   run when NEKO_TOP_RUN_SENSITIVITY_REGRESSION is set; otherwise
#   run_sensitivity_regression_check.sh exits 77, the SKIP_RETURN_CODE set
#   below, so CTest reports them as skipped. This mirrors the opt-in
#   pattern already used for tests/regression/valgrind (there gated on
#   `valgrind` being installed; here gated on an explicit opt-in since the
#   tool is always installed).
#
# Measured wall times of the slow tier, one run each (double precision, CPU
# backend, two MPI ranks, the whole test including the reference comparison):
# brinkman_dissipation 808 s, viscous_dissipation 805 s, dissipation 812 s and
# dissipation_weights 818 s, each 45 % of its 1800 s TIMEOUT (all four
# directions); passive_scalar 2473 s, 46 % of 5400 s, and scalar_mixing
# 3572 s, 50 % of 7200 s (both with `gradient` and `local` only, see their
# case files). Together 9288 s, about 2 h 35 min, without
# two_volume_constraints and objective_and_constraint, which were not timed
# in this tier. A fast case takes a few seconds. The TIMEOUTs are 300 s for
# the fast tier, 5400 s for passive_scalar, 7200 s for scalar_mixing and
# 1800 s for the rest; none of them rests on these single runs.
#
# All cases share one RESOURCE_LOCK because they write into the same
# WORKING_DIRECTORY and reuse one generated mesh (see
# run_sensitivity_regression_check.sh), so ctest never runs two of them at
# once, regardless of -j.

# Runtime environment for Neko tools (genmeshbox) and libraries.
set(neko_PATH "${neko_PREFIX}/bin:$ENV{PATH}")
string(REPLACE ";" ":" neko_LD_LIBRARY_PATH
    "${neko_LIBRARY_DIRS}:$ENV{LD_LIBRARY_PATH}")

add_test(NAME sensitivity_regression_build
    COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}
        --target reg_problem_tester_sensitivity_bin
)
set_tests_properties(sensitivity_regression_build PROPERTIES
    LABELS "regression;sensitivity"
    TIMEOUT 900
)

# Fast tier. The test command sets NEKO_TOP_RUN_SENSITIVITY_REGRESSION=1
# itself, so these cases run whatever the caller's environment and are
# never skipped.
set(sensitivity_regression_fast_cases
    "unsteady_viscous_dissipation"
    "unsteady_brinkman_dissipation"

    # Matched no-dealiasing counterparts of the two unsteady cases above.
    # They pin every over-integration flag that applies to them explicitly
    # to `false` (as their `true` counterparts pin theirs to `true`), so
    # both code paths keep permanent reference-backed coverage instead of
    # the lane tracking whatever the flag defaults happen to be. They were
    # chosen because the unsteady pair runs in ~15 s, unlike the slow tier
    # below, which is also why they sit in this tier.
    "unsteady_viscous_dissipation_nodealias"
    "unsteady_brinkman_dissipation_nodealias"
)

# Slow tier. passive_scalar runs ten times as many timesteps per solve as
# the other slow cases (end_time 10.0 vs 1.0 at the same timestep), so it
# gets a larger TIMEOUT rather than a shared one sized for the cheaper
# cases.
#
# two_volume_constraints and objective_and_constraint are the multi-target
# cases: the first checks two constraints in one run, which is what the
# (n_constraints, n_design) sensitivity layout has to be right for, and the
# second checks an objective and a constraint together, which the old
# single-target dispatch refused outright. Both are copies of the cheap
# unsteady case (five timesteps), so they cost seconds rather than the
# minutes the steady cases take.
#
# scalar_mixing needs its own mesh and its own resolution (see
# run_sensitivity_regression_check.sh): it is the only non-periodic-y case
# here, since it splits a real y in [0,1] outlet into quarters. Its
# end_time (5.0) and Pe (1000) were re-measured from scratch after the Neko
# inlet fix c528651e9 -- before it, `expression_dirichlet` never set
# bc_type and this case had no scalar inflow at all, so every parameter
# derived against it, including the 185.0 end_time this comment used to
# justify, was void. Its dt is the same 1.0e-3 the rest of the suite uses;
# the smaller dt an older comment described was suppressing an instability
# whose real cause was the extrapolation order. See the case file's own
# header comment for all of those derivations. It remains the most
# expensive case in this suite, but by a factor of a few rather than of
# hundreds.
set(sensitivity_regression_slow_cases
    "viscous_dissipation"
    "brinkman_dissipation"
    "dissipation"
    "dissipation_weights"
    "passive_scalar"

    # The multi-target and scalar-mixing cases described above the list.
    "two_volume_constraints"
    "objective_and_constraint"
    "scalar_mixing"
)

foreach(case_name ${sensitivity_regression_fast_cases})
    add_test(NAME ${case_name}_sensitivity_regression
        COMMAND ${CMAKE_COMMAND} -E env
            PATH=${neko_PATH}
            LD_LIBRARY_PATH=${neko_LD_LIBRARY_PATH}
            NEKO_DIR=${neko_PREFIX}
            NEKO_TOP_RUN_SENSITIVITY_REGRESSION=1
            bash ${CMAKE_CURRENT_SOURCE_DIR}/run_sensitivity_regression_check.sh
            $<TARGET_FILE:reg_problem_tester_sensitivity_bin>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/${case_name}.case
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(${case_name}_sensitivity_regression PROPERTIES
        DEPENDS "sensitivity_regression_build"
        LABELS "regression;sensitivity"
        RESOURCE_LOCK "sensitivity_regression_workspace"
        TIMEOUT 300
    )
endforeach()

foreach(case_name ${sensitivity_regression_slow_cases})
    # scalar_mixing's mesh (26x13 elements, see
    # run_sensitivity_regression_check.sh) is ~2.7x the element count of the
    # 16x8 shared box the other cases use, and its end_time is 5x the
    # steady siblings' -- the most expensive case in this suite. A higher
    # MPI rank count
    # was tried here to keep its wall time tractable (8 measured ~2.75x
    # faster than 2 on an isolated benchmark) and REJECTED for a measured
    # reason: this container's /dev/shm is capped at 64 MiB (see the
    # neko-container-environment skill), and OpenMPI's vader BTL requests a
    # 16 MiB sm_segment per rank -- 8 ranks demands 128 MiB, which cannot
    # fit regardless of stale-segment cleanup. Measured directly: an 8-rank
    # run of this exact case failed after 123.6s with repeated "not enough
    # space for .../sm_segment..." warnings and OSC UCX errors, not a clean
    # FD-tolerance verdict. Stays at the suite default (2 ranks, 32 MiB,
    # comfortable headroom) rather than any rank count above 4.
    add_test(NAME ${case_name}_sensitivity_regression
        COMMAND ${CMAKE_COMMAND} -E env
            PATH=${neko_PATH}
            LD_LIBRARY_PATH=${neko_LD_LIBRARY_PATH}
            NEKO_DIR=${neko_PREFIX}
            bash ${CMAKE_CURRENT_SOURCE_DIR}/run_sensitivity_regression_check.sh
            $<TARGET_FILE:reg_problem_tester_sensitivity_bin>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/${case_name}.case
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    if(case_name STREQUAL "passive_scalar")
        set(case_timeout 5400)
    elseif(case_name STREQUAL "scalar_mixing")
        # Measured: one run of the whole test, `gradient` and `local` only
        # (11 solves), took 3572 s, 50 % of the 7200 s TIMEOUT (double
        # precision, CPU, two ranks, one run). The 7200 s was set earlier,
        # for a seven-solve check with a slowest recorded run of 4417 s; it
        # leaves room for machine load without letting a hung run sit for
        # hours. The 48 h that used to sit here was sized for the
        # pre-inlet-fix end_time of 185, which is gone.
        set(case_timeout 7200)
    else()
        set(case_timeout 1800)
    endif()
    set_tests_properties(${case_name}_sensitivity_regression PROPERTIES
        DEPENDS "sensitivity_regression_build"
        LABELS "regression;sensitivity;sensitivity_slow"
        RESOURCE_LOCK "sensitivity_regression_workspace"
        SKIP_RETURN_CODE 77
        TIMEOUT ${case_timeout}
    )
endforeach()

# --------------------------------------------------------------------------- #
# Report a slow tier that was not opted in as a failure.
#
# CTest's summary line ("X% tests passed, Y tests failed out of Z") does not
# count a SKIP_RETURN_CODE test as failed, so a run with the slow tier
# skipped reads as a full pass unless the "did not run" list below it is
# read too. This test puts the opt-in state into the pass/fail count: it
# passes when NEKO_TOP_RUN_SENSITIVITY_REGRESSION is set to a non-empty
# value and otherwise fails, under a name that says why, printing how to
# opt in. It is labelled "sensitivity" and "sensitivity_slow" but not
# "regression", so `ctest -L regression` never selects it, while
# `ctest -L sensitivity` and an unfiltered `ctest` do. Those two therefore
# exit non-zero unless the slow tier is opted in, and opting in runs the
# whole slow tier, about 2 h 35 min by the timings above (single runs).
# `ctest -LE sensitivity_slow` runs everything else, the fast tier included.
list(LENGTH sensitivity_regression_slow_cases n_slow_cases)
set(slow_tier_sentinel
    "sensitivity_slow_tier_opted_in__${n_slow_cases}_cases_else_all_skipped")
add_test(NAME ${slow_tier_sentinel}
    COMMAND bash -c "test -n \"$NEKO_TOP_RUN_SENSITIVITY_REGRESSION\" || \
        (echo 'Set NEKO_TOP_RUN_SENSITIVITY_REGRESSION=1 to opt in.' >&2 && \
        exit 1)"
)
set_tests_properties(${slow_tier_sentinel} PROPERTIES
    LABELS "sensitivity;sensitivity_slow"
    TIMEOUT 10
)

# --------------------------------------------------------------------------- #
