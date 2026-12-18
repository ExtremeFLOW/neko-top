# CMakeLists.txt for the optimizer unit tests.

set(CMAKE_FOLDER "Tests/Unit/Optimizer")

# ============================================================================ #
# steepest_descent_kernels: hand-computed checks of the D22-D24 kernels,
# via both the device-dispatch path (steepest_descent_math) and the CPU
# kernels directly. No mesh, no case file, no HDF5: must pass unconditionally.

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/steepest_descent_kernels)

add_pfunit_ctest(steepest_descent_kernels
    TEST_SOURCES steepest_descent_kernels.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/steepest_descent_kernels
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)
add_dependencies(Unit steepest_descent_kernels)
set_tests_properties(steepest_descent_kernels PROPERTIES
    LABELS "unit;optimizer"
    ENVIRONMENT
        "NEKO_LOG_FILE=steepest_descent_kernels_neko.log;\
NEKO_TOP_LOG_FILE=steepest_descent_kernels_neko-top.log"
    TIMEOUT 120
)
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(steepest_descent_kernels PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# mma_optimizer_feasibility: the constraint check on the final design of the
# MMA optimizer accepts constraint values that are not positive, and rejects
# any value above zero and a NaN. A pure function, so no mesh, no case file
# and no HDF5.

add_pfunit_ctest(mma_optimizer_feasibility
    TEST_SOURCES mma_optimizer_feasibility.pf
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)
add_dependencies(Unit mma_optimizer_feasibility)
set_tests_properties(mma_optimizer_feasibility PROPERTIES
    LABELS "unit;optimizer"
    TIMEOUT 120
)
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mma_optimizer_feasibility PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# optimizer_registry: the registration of user-defined optimizers, and their
# creation by optimizer_factory. No mesh, no simulation and no HDF5, and
# nothing in it depends on the number of ranks.

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/optimizer_registry)

add_pfunit_ctest(optimizer_registry
    TEST_SOURCES optimizer_registry.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/optimizer_registry
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)
add_dependencies(Unit optimizer_registry)
set_tests_properties(optimizer_registry PROPERTIES
    LABELS "unit;optimizer"
    ENVIRONMENT
        "NEKO_LOG_FILE=optimizer_registry_neko.log;\
NEKO_TOP_LOG_FILE=optimizer_registry_neko-top.log"
    TIMEOUT 120
)
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(optimizer_registry PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# steepest_descent_convergence: trajectory, pinning, zero-gradient and CSV
# continuation-column checks, via the real optimizer (optimizer_factory).
# No HDF5. Two ranks with an uneven split, since neko_init()'s setUp does a
# collective MPI_Comm_dup that a single-rank subtest would hang against.

file(MAKE_DIRECTORY
    ${CMAKE_CURRENT_BINARY_DIR}/run/steepest_descent_convergence)

add_pfunit_ctest(steepest_descent_convergence
    TEST_SOURCES steepest_descent_convergence.pf
    WORKING_DIRECTORY
        ${CMAKE_CURRENT_BINARY_DIR}/run/steepest_descent_convergence
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)
add_dependencies(Unit steepest_descent_convergence)
set_tests_properties(steepest_descent_convergence PROPERTIES
    LABELS "unit;optimizer"
    ENVIRONMENT
        "NEKO_LOG_FILE=steepest_descent_convergence_neko.log;\
NEKO_TOP_LOG_FILE=steepest_descent_convergence_neko-top.log"
    TIMEOUT 120
)
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(steepest_descent_convergence PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# optimizer_reinit: an MMA optimizer freed and initialised again from JSON
# must not carry over the runtime estimate or the design-change norm of its
# first run. A stub design, so no mesh, case file or HDF5. A directory of its
# own, since the optimizer looks for checkpoints to restart from.

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/optimizer_reinit)

add_pfunit_ctest(optimizer_reinit
    TEST_SOURCES optimizer_reinit.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/optimizer_reinit
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)
add_dependencies(Unit optimizer_reinit)
set_tests_properties(optimizer_reinit PROPERTIES
    LABELS "unit;optimizer"
    ENVIRONMENT
        "NEKO_LOG_FILE=optimizer_reinit_neko.log;\
NEKO_TOP_LOG_FILE=optimizer_reinit_neko-top.log"
    TIMEOUT 120
)
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(optimizer_reinit PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# optimizer_projection: the MMA and steepest-descent optimizers project every
# sensitivity through the design, whatever its type. A stub design that
# counts its projections, so no mesh, case file or HDF5. A directory of its
# own, since the optimizer looks for checkpoints to restart from.

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/optimizer_projection)

add_pfunit_ctest(optimizer_projection
    TEST_SOURCES optimizer_projection.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/optimizer_projection
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)
add_dependencies(Unit optimizer_projection)
set_tests_properties(optimizer_projection PROPERTIES
    LABELS "unit;optimizer"
    ENVIRONMENT "NEKO_LOG_FILE=optimizer_projection.log"
    TIMEOUT 120
)
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(optimizer_projection PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# mma_optimizer_log: the log of the MMA optimizer has the column of the
# scaling factor of the constraints only when there are any. A stub design
# without objectives or constraints, so no mesh, case file or HDF5. A
# directory of its own for the log file.

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/mma_optimizer_log)

add_pfunit_ctest(mma_optimizer_log
    TEST_SOURCES mma_optimizer_log.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/mma_optimizer_log
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)
add_dependencies(Unit mma_optimizer_log)
set_tests_properties(mma_optimizer_log PROPERTIES
    LABELS "unit;optimizer"
    ENVIRONMENT "NEKO_LOG_FILE=mma_optimizer_log.log"
    TIMEOUT 120
)
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mma_optimizer_log PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# Everything below this point requires HDF5: the pre-existing MMA
# save/restart test, and the steepest-descent delta/xold1/xold2 checkpoint
# test. CI most likely builds without HDF5, so anything placed below this
# guard would silently vanish from that build -- which is exactly why the
# two tests above are defined before it.

if (NOT HAVE_HDF5)
    message(STATUS "Skipping optimizer_checkpoint test since HDF5 is not found")
    message(STATUS "Skipping steepest_descent_checkpoint test since HDF5 is not found")
    return()
endif()

# Ensure the Neko binaries can be added to the PATH and the library directories
set(neko_PATH "${neko_PREFIX}/bin:$ENV{PATH}")
string(REPLACE ";" ":"
    neko_LD_LIBRARY_PATH "${neko_LIBRARY_DIRS}:$ENV{LD_LIBRARY_PATH}")

# ============================================================================ #
# Define the test preparation to be run before the test
# This test requires the neko library to be built and installed

# Prepare case file
add_custom_command(
    OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/checkpoint.case
    COMMENT "Copying case file to the test directory"
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/checkpoint.case
        ${CMAKE_CURRENT_BINARY_DIR}/checkpoint.case
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_custom_target(optimizer_checkpoint_case
    DEPENDS ${CMAKE_CURRENT_BINARY_DIR}/checkpoint.case
)

# Prepare script to setup mesh
add_custom_command(
    OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/prepare.sh
    COMMENT "Copying and execute prepare script"
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/prepare.sh
        ${CMAKE_CURRENT_BINARY_DIR}/prepare.sh
    COMMAND ${CMAKE_COMMAND} -E env
        LD_LIBRARY_PATH="${neko_LD_LIBRARY_PATH}" PATH="${neko_PATH}"
        ${CMAKE_CURRENT_BINARY_DIR}/prepare.sh > ${CMAKE_CURRENT_BINARY_DIR}/prepare.log
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_custom_target(optimizer_checkpoint_prepare
    DEPENDS ${CMAKE_CURRENT_BINARY_DIR}/prepare.sh
)

# ============================================================================ #
# Define the test itself

add_pfunit_ctest(optimizer_checkpoint
    TEST_SOURCES optimizer_checkpoint.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)

add_dependencies(Unit optimizer_checkpoint)

# Set test properties
set_tests_properties(optimizer_checkpoint PROPERTIES
    LABELS "unit;optimizer;hdf5"
    ENVIRONMENT
        "NEKO_LOG_FILE=optimizer_checkpoint_neko.log;\
NEKO_TOP_LOG_FILE=optimizer_checkpoint_neko-top.log"
    TIMEOUT 600
)

# Add dependencies to ensure preparation is done before the test runs
add_dependencies(optimizer_checkpoint
    optimizer_checkpoint_prepare
    optimizer_checkpoint_case
)

# Clear old log and temporary files before running the test. This is a CTest
# fixture, not a build-time custom command: a build-time step only runs once
# per configure (its OUTPUT file makes it look up to date on every later
# rebuild), so it would not clean up state left behind by the *previous test
# run* -- which is exactly when cleanup is needed, e.g. so that a repeat
# `ctest -R optimizer_checkpoint` in an existing build directory does not
# see leftover checkpoint files and abort with `save_checkpoint`'s
# already-contains-group ERROR STOP.
add_test(NAME optimizer_checkpoint_cleanup
    COMMAND ${CMAKE_COMMAND} -E rm -f
        ${CMAKE_CURRENT_BINARY_DIR}/optimizer_checkpoint.h5
        ${CMAKE_CURRENT_BINARY_DIR}/optimizer_checkpoint_neko.log
        ${CMAKE_CURRENT_BINARY_DIR}/optimizer_checkpoint_neko-top.log
        ${CMAKE_CURRENT_BINARY_DIR}/optimization_data.csv
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(optimizer_checkpoint_cleanup PROPERTIES
    FIXTURES_SETUP optimizer_checkpoint_fixture
)
add_test(NAME optimizer_checkpoint_cleanup_checkpoints
    COMMAND ${CMAKE_COMMAND} -E rm -rf
        ${CMAKE_CURRENT_BINARY_DIR}/checkpoints
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(optimizer_checkpoint_cleanup_checkpoints PROPERTIES
    FIXTURES_SETUP optimizer_checkpoint_fixture
)
set_tests_properties(optimizer_checkpoint PROPERTIES
    FIXTURES_REQUIRED optimizer_checkpoint_fixture
)

# Disable treating unused-variable as error for pfunit tests
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(optimizer_checkpoint PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

# ============================================================================ #
# steepest_descent_checkpoint: HDF5 round-trip of the private delta/xold1/
# xold2 state, and of the base-class continuation-on-restart fix. Its own
# WORKING_DIRECTORY, so it cannot collide with optimizer_checkpoint's
# cleanup fixture above under `ctest --parallel`.

file(MAKE_DIRECTORY
    ${CMAKE_CURRENT_BINARY_DIR}/run/steepest_descent_checkpoint)

add_pfunit_ctest(steepest_descent_checkpoint
    TEST_SOURCES steepest_descent_checkpoint.pf
    WORKING_DIRECTORY
        ${CMAKE_CURRENT_BINARY_DIR}/run/steepest_descent_checkpoint
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)
add_dependencies(Unit steepest_descent_checkpoint)
set_tests_properties(steepest_descent_checkpoint PROPERTIES
    LABELS "unit;optimizer;hdf5"
    ENVIRONMENT
        "NEKO_LOG_FILE=steepest_descent_checkpoint_neko.log;\
NEKO_TOP_LOG_FILE=steepest_descent_checkpoint_neko-top.log"
    TIMEOUT 120
)
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(steepest_descent_checkpoint PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()
