# CMakeLists.txt for the unit tests of the perturbation directions of the
# finite-difference check (tests/shared/fd_directions.f90) and of the
# extrapolations it asserts on (tests/shared/fd_criterion.f90). Synthetic
# fields only, no mesh; every test runs on one and on two ranks, with the
# field split between them.

set(CMAKE_FOLDER "Tests/Unit/FDDirections")

add_pfunit_ctest(fd_directions_test
    TEST_SOURCES fd_directions_test.pf
    OTHER_SOURCES
        ${SHARED_TEST_SOURCES}/fd_criterion.f90
        ${SHARED_TEST_SOURCES}/fd_directions.f90
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)

add_dependencies(Unit fd_directions_test)

set_tests_properties(fd_directions_test PROPERTIES
    LABELS "unit;fd_criterion"
    ENVIRONMENT
        "NEKO_LOG_FILE=fd_directions_test_neko.log;\
NEKO_TOP_LOG_FILE=fd_directions_test_neko-top.log"
    TIMEOUT 120
)

# Disable treating unused-variable as error for pfunit tests
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(fd_directions_test PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
    )
endif()
