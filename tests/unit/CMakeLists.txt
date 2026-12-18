# ============================================================================ #
# Neko-TOP tests
# ============================================================================ #
# This CMakeLists.txt file is used to define the tests for the Neko-TOP
# library. The tests are defined using the pFUnit testing framework, which
# is a Fortran testing framework that is also used by Neko.
#
# ============================================================================ #
# Setup the Neko-TOP tests
# ============================================================================ #
# The unit tests should be self contained and not depend on any external
# libraries or files outside of the Neko-TOP library. Each test is defined in a
# ".pf" file, which contains the test code and any necessary setup. The tests
# are compiled and linked against the Neko-TOP library and the MPI library.
#
# A new test is registered in the CMakeLists.txt of the folder that holds its
# ".pf" file, with the `add_pfunit_ctest` command, which creates a CTest target
# for the test; copy a neighbouring registration there. A new folder also needs
# an `add_subdirectory` line below. The tests are organized into a "Tests/Unit"
# folder in the CMake project for better organization.
#
# The `PFUNIT_TEST_SOURCES` list below is a shared list whose tests run with
# two ranks on CPU and one on a device. It is set empty here and no
# CMakeLists.txt adds to it, so it registers no tests. The few tests registered
# directly in this file follow it, each with its own rank count.
#
# In addition to the simple unit tests using PFUnit, this file also includes
# the subdirectory for sensitivity tests and other more complex tests.

# Ensure that the BUILD_TESTING option is enabled.
if (BUILD_TESTING)
    message(STATUS "Building Neko-TOP unit tests.")
else()
    return()
endif()

# Find the pFUnit package. This is required to build the unit tests.
find_package(PFUNIT REQUIRED HINTS ${PFUNIT_DIR})

add_custom_target(Unit COMMENT "Build all unit tests.")
set_target_properties(Unit PROPERTIES
    FOLDER "Tests/Unit"
    EXCLUDE_FROM_ALL $<IF:$<BOOL:${BUILD_TESTING}>,FALSE,TRUE>
)
add_dependencies(Tests Unit)

# Add the more complex tests that require additional setup or dependencies.
add_subdirectory(sensitivity)
add_subdirectory(objectives)
add_subdirectory(checkpointing)
add_subdirectory(optimizer)
add_subdirectory(mapping)
add_subdirectory(adjoint)
add_subdirectory(fd_criterion)
add_subdirectory(fd_directions)
add_subdirectory(fd_argmax_probe)
add_subdirectory(mma)
add_subdirectory(constraints)
add_subdirectory(continuation)
add_subdirectory(design)

# ============================================================================ #
# Add the listed tests to the CMake project.

# Create a file list of the pFUnit test sources. These should be relative paths.
set(PFUNIT_TEST_SOURCES "" CACHE INTERNAL "List of pFUnit test source files.")

foreach(pf_file ${PFUNIT_TEST_SOURCES})
    # Ensure the path is relative to the tests/unit directory.
    get_filename_component(pf_file_abs "${pf_file}"
        ABSOLUTE BASE_DIR ${CMAKE_SOURCE_DIR}/tests/unit)

    # Check if the file exists before proceeding.
    if(NOT EXISTS ${pf_file_abs})
        message(FATAL_ERROR "Test file ${pf_file} does not exist.")
    endif()

    # Get the name and relative path of the test file.
    get_filename_component(pf_file_path ${pf_file} DIRECTORY)
    get_filename_component(pf_file_name_we ${pf_file} NAME_WE)

    # Create the test name by combining the path and name. if the path is not empty,
    # it will be included in the test name.
    if (pf_file_path)
        string(REPLACE "/" "-" pf_file_path "${pf_file_path}")
        set(test_name "${pf_file_path}-${pf_file_name_we}")
    else()
        set(test_name "${pf_file_name_we}")
    endif()

    # Add the test to the CMake project.
    add_pfunit_ctest(${test_name}
        TEST_SOURCES ${pf_file}
        LINK_LIBRARIES Neko-TOP::neko-top
        MAX_PES $<IF:$<NOT:$<STREQUAL:${DEVICE_TYPE},CPU>>,1,2>
    )

    # Disable treating unused-variable as error for pfunit tests
    if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(${test_name} PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
        )
    endif()

    set_target_properties(${test_name} PROPERTIES
        FOLDER "Tests/Unit"
    )
    set_tests_properties(${test_name} PROPERTIES
        LABELS "unit"
        ENVIRONMENT
            "NEKO_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/${test_name}_neko.log;\
NEKO_TOP_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/${test_name}_neko-top.log"
        TIMEOUT 120
    )
    add_dependencies(Unit ${test_name})
endforeach()

# ============================================================================ #
# Tests of the interaction between ranks. These run with two ranks on every
# backend, rather than with two on CPU and one on a device like the tests
# above. On a device build the two ranks share the device.

# problem-time_window: the tests are declared for two ranks. Each rank
# accumulates the time-window average on its own and must get it right, so the
# accumulation cannot rely on a collective.
add_pfunit_ctest(problem-time_window
    TEST_SOURCES problem/time_window.pf
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(problem-time_window PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

set_target_properties(problem-time_window PROPERTIES
    FOLDER "Tests/Unit"
)
set_tests_properties(problem-time_window PROPERTIES
    LABELS "unit"
    ENVIRONMENT
    "NEKO_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/problem-time_window_neko.log;\
NEKO_TOP_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/problem-time_window_neko-top.log"
    TIMEOUT 120
)
add_dependencies(Unit problem-time_window)

# mma-io_hdf5: the MMA state is written to and read back from one HDF5 file in
# parallel, each rank its own slice, with a different number of design
# variables on each rank.
if (HAVE_HDF5)
    add_pfunit_ctest(mma-io_hdf5
        TEST_SOURCES mma/io_hdf5.pf
        LINK_LIBRARIES Neko-TOP::neko-top
        MAX_PES 2
    )

    if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(mma-io_hdf5 PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
        )
    endif()

    set_target_properties(mma-io_hdf5 PROPERTIES
        FOLDER "Tests/Unit"
    )
    set_tests_properties(mma-io_hdf5 PROPERTIES
        LABELS "unit"
        ENVIRONMENT
        "NEKO_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/mma-io_hdf5_neko.log;\
NEKO_TOP_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/mma-io_hdf5_neko-top.log"
        TIMEOUT 120
    )
    add_dependencies(Unit mma-io_hdf5)
endif()

# ============================================================================ #
# Tests that need a single rank only. These run with one rank on every backend,
# rather than with two on CPU and one on a device like the tests above.

add_pfunit_ctest(problem-functional_name
    TEST_SOURCES problem/functional_name.pf
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(problem-functional_name PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

set_target_properties(problem-functional_name PROPERTIES
    FOLDER "Tests/Unit"
)
set_tests_properties(problem-functional_name PROPERTIES
    LABELS "unit"
    ENVIRONMENT
    "NEKO_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/problem-functional_name_neko.log;\
NEKO_TOP_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/problem-functional_name_neko-top.log"
    TIMEOUT 120
)
add_dependencies(Unit problem-functional_name)

add_pfunit_ctest(problem-sample_time
    TEST_SOURCES problem/sample_time.pf
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(problem-sample_time PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

set_target_properties(problem-sample_time PROPERTIES
    FOLDER "Tests/Unit"
)
set_tests_properties(problem-sample_time PROPERTIES
    LABELS "unit"
    ENVIRONMENT
    "NEKO_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/problem-sample_time_neko.log;\
NEKO_TOP_LOG_FILE=${CMAKE_BINARY_DIR}/tests/unit/problem-sample_time_neko-top.log"
    TIMEOUT 120
)
add_dependencies(Unit problem-sample_time)

# problem-functional_registry: the registration of user-defined objectives
# and constraints, and their creation by the factories. Nothing in it depends
# on the number of ranks.
add_pfunit_ctest(problem-functional_registry
    TEST_SOURCES problem/functional_registry.pf
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(problem-functional_registry PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()

set_target_properties(problem-functional_registry PROPERTIES
    FOLDER "Tests/Unit"
)
set_tests_properties(problem-functional_registry PROPERTIES
    LABELS "unit"
    ENVIRONMENT
    "NEKO_LOG_FILE=${CMAKE_CURRENT_BINARY_DIR}/problem-functional_registry_neko.log;\
NEKO_TOP_LOG_FILE=${CMAKE_CURRENT_BINARY_DIR}/problem-functional_registry_neko-top.log"
    TIMEOUT 120
)
add_dependencies(Unit problem-functional_registry)
