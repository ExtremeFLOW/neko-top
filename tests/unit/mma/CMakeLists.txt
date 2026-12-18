# CMakeLists.txt for the MMA unit tests.
#
# mma_device_maxval3: the device maximum that bounds the step length of the
# device pdip subsolver must equal the same maximum on the host. It checks the
# device backend only, and passes without checking anything in a CPU build.
#
# mma_kkt_nan: a NaN sensitivity on one rank must make the max-norm of the CPU
# KKT residual NaN on every rank, for both subsolvers, so that the optimiser
# cannot read a NaN design as converged. It needs two ranks on every backend,
# so it is registered here rather than in the shared list in the parent
# CMakeLists.txt, which runs device builds with a single rank.
#
# mma_empty_rank: an MMA solve with every design variable on one of the two
# ranks must match the same solve spread over both, for both subsolvers and
# both backends. It needs two ranks on every backend, for the same reason.
#
# mma_dip_bisection: with the option bisection, the dual subsolver for a
# single constraint must converge on a subproblem on which the plain Newton
# iteration on the multiplier cycles between two plateaus of the dual
# derivative, and must log an epsilon level that ends unconverged. The option
# must be off by default, and an error with pdip or more than one constraint.
# The design variables are spread over two ranks, so it is registered here
# like the other two-rank tests.
#
# mma_checkpoint_cpu_backend: saving an HDF5 checkpoint of a cpu-backend MMA
# must not change its state, which on a device build lives only on the host.
# It needs HDF5 and two ranks on every backend, for the same reason.
#
# mma_empty_rank_hdf5: an HDF5 checkpoint of an MMA with every design variable
# on one of the two ranks must round-trip. It needs HDF5 and two ranks on
# every backend, for the same reason.

set(CMAKE_FOLDER "Tests/Unit/MMA")

# ============================================================================ #
# Define the tests themselves

add_pfunit_ctest(mma_device_maxval3
    TEST_SOURCES mma_device_maxval3.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)

add_dependencies(Unit
    mma_device_maxval3
)

set_tests_properties(mma_device_maxval3 PROPERTIES
    LABELS "unit;mma"
    ENVIRONMENT
        "NEKO_LOG_FILE=mma_device_maxval3_neko.log;\
NEKO_TOP_LOG_FILE=mma_device_maxval3_neko-top.log"
    TIMEOUT 120
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mma_device_maxval3 PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

add_pfunit_ctest(mma_kkt_nan
    TEST_SOURCES mma_kkt_nan.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)

add_dependencies(Unit
    mma_kkt_nan
)

# Set test properties
set_tests_properties(mma_kkt_nan PROPERTIES
    LABELS "unit;mma"
    ENVIRONMENT
        "NEKO_LOG_FILE=mma_kkt_nan_neko.log;\
NEKO_TOP_LOG_FILE=mma_kkt_nan_neko-top.log"
    TIMEOUT 120
)

# Disable treating unused-variable as error for pfunit tests
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mma_kkt_nan PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

add_pfunit_ctest(mma_empty_rank
    TEST_SOURCES mma_empty_rank.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)

add_dependencies(Unit
    mma_empty_rank
)

set_tests_properties(mma_empty_rank PROPERTIES
    LABELS "unit;mma"
    ENVIRONMENT
        "NEKO_LOG_FILE=mma_empty_rank_neko.log;\
NEKO_TOP_LOG_FILE=mma_empty_rank_neko-top.log"
    TIMEOUT 120
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mma_empty_rank PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

add_pfunit_ctest(mma_dip_bisection
    TEST_SOURCES mma_dip_bisection.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)

add_dependencies(Unit
    mma_dip_bisection
)

set_tests_properties(mma_dip_bisection PROPERTIES
    LABELS "unit;mma"
    ENVIRONMENT
        "NEKO_LOG_FILE=mma_dip_bisection_neko.log;\
NEKO_TOP_LOG_FILE=mma_dip_bisection_neko-top.log"
    TIMEOUT 120
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mma_dip_bisection PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

if (HAVE_HDF5)
    add_pfunit_ctest(mma_checkpoint_cpu_backend
        TEST_SOURCES mma_checkpoint_cpu_backend.pf
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LINK_LIBRARIES Neko-TOP::neko-top
        MAX_PES 2
    )

    add_dependencies(Unit
        mma_checkpoint_cpu_backend
    )

    set_tests_properties(mma_checkpoint_cpu_backend PROPERTIES
        LABELS "unit;mma"
        ENVIRONMENT
            "NEKO_LOG_FILE=mma_checkpoint_cpu_backend_neko.log;\
NEKO_TOP_LOG_FILE=mma_checkpoint_cpu_backend_neko-top.log"
        TIMEOUT 120
    )

    if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(mma_checkpoint_cpu_backend PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
        )
    endif()

    add_pfunit_ctest(mma_empty_rank_hdf5
        TEST_SOURCES mma_empty_rank_hdf5.pf
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LINK_LIBRARIES Neko-TOP::neko-top
        MAX_PES 2
    )

    add_dependencies(Unit
        mma_empty_rank_hdf5
    )

    set_tests_properties(mma_empty_rank_hdf5 PROPERTIES
        LABELS "unit;mma"
        ENVIRONMENT
            "NEKO_LOG_FILE=mma_empty_rank_hdf5_neko.log;\
NEKO_TOP_LOG_FILE=mma_empty_rank_hdf5_neko-top.log"
        TIMEOUT 120
    )

    if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(mma_empty_rank_hdf5 PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
        )
    endif()
endif()

# mma_unconstrained: MMA without constraints (m = 0) must initialise without
# a0, a, c and d, re-initialise to and from m = 1, and update and check KKT
# without constraint data, converging to the closed-form minimiser of a
# separable quadratic with box bounds, with every design variable on one
# rank or spread over two. A problem with constraints must raise exactly one
# error per call for missing a0, a, c, d, fval or dfdx, and auto_scale,
# scale, max_iter, epsimin and bisection without constraints are not read
# and change nothing. Two ranks on every backend, as above.
add_pfunit_ctest(mma_unconstrained
    TEST_SOURCES mma_unconstrained.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)

add_dependencies(Unit
    mma_unconstrained
)

set_tests_properties(mma_unconstrained PROPERTIES
    LABELS "unit;mma"
    ENVIRONMENT
        "NEKO_LOG_FILE=mma_unconstrained_neko.log;\
NEKO_TOP_LOG_FILE=mma_unconstrained_neko-top.log"
    TIMEOUT 120
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mma_unconstrained PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# mma_unconstrained_hdf5: an HDF5 checkpoint of an MMA without constraints
# must round-trip, hold no datasets of a0, a, c and d nor the attributes
# max_iter and epsimin, ignore those attributes where an earlier version
# wrote them, and resume to the same design bit for bit, with the design
# variables spread over both ranks and on either one. Every mismatch in m
# must be an error, also for a checkpoint with the one dummy constraint that
# earlier versions gave a problem without constraints. It needs HDF5 and two
# ranks on every backend, as above.
if (HAVE_HDF5)
    add_pfunit_ctest(mma_unconstrained_hdf5
        TEST_SOURCES mma_unconstrained_hdf5.pf
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LINK_LIBRARIES Neko-TOP::neko-top
        MAX_PES 2
    )

    add_dependencies(Unit
        mma_unconstrained_hdf5
    )

    set_tests_properties(mma_unconstrained_hdf5 PROPERTIES
        LABELS "unit;mma"
        ENVIRONMENT
            "NEKO_LOG_FILE=mma_unconstrained_hdf5_neko.log;\
NEKO_TOP_LOG_FILE=mma_unconstrained_hdf5_neko-top.log"
        TIMEOUT 120
    )

    if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(mma_unconstrained_hdf5 PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
        )
    endif()
endif()
